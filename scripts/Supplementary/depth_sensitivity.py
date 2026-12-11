#!/usr/bin/env python3
"""Rebuild Fig. S1 and its public source estimates."""
import os
from pathlib import Path


import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform
from scipy.stats import spearmanr
import patsy
import statsmodels.api as sm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

ROOT = Path(__file__).resolve().parents[2]
F5 = ROOT / "data/controlled/models"
QC = ROOT / "data/controlled/qc"
OUT_FIG = ROOT / "results/Supplementary"
OUT_TAB = OUT_FIG
OUT_FIG.mkdir(parents=True, exist_ok=True)
# ------------------------------------------------------------------ Load data
s700 = pd.read_csv(f"{F5}/hbn_samples_700.tsv", sep="\t")
dc = pd.read_csv(f"{F5}/_depth_cache.tsv", sep="\t")
fqc = pd.read_csv(QC / "fastp_summary.csv")
sp = pd.read_csv(f"{F5}/hbn_species_335x700_renormalised.tsv", sep="\t", index_col=0)
pref56 = pd.read_csv(ROOT / "data/Fig3/selection.tsv", sep="\t")
pref49_raw = pref56[pref56["preferential_increase"] == True]["species"].tolist()

city_en = {"北京": "Beijing", "广州": "Guangzhou", "杭州": "Hangzhou", "济南": "Jinan", "西安": "Xi'an"}
s700["city_en"] = s700["city"].map(city_en)
s700["raw_id"] = s700["sample_id"].str.replace("_v202403", "", regex=False)
dc["raw_id"] = dc["sample_id"].str.replace("_v202403", "", regex=False)

m = (
    s700.merge(dc[["raw_id", "reads"]], on="raw_id", how="left")
        .merge(fqc[["sample", "raw_pairs", "clean_pairs", "q20_rate", "q30_rate", "gc_content", "microbial_pairs", "host_rate"]],
               left_on="raw_id", right_on="sample", how="left")
)
m["reads_imp"] = m["reads"].fillna(m["reads"].median())

# Load the 8 contaminant-dropped samples from Table S1 Excluded_Samples sheet
excl_df = pd.read_csv(QC / "excluded_samples.tsv", sep="\t")
vendor = pd.read_csv(QC / "vendor_reads.tsv", sep="\t")[["Sample", "Clean Reads"]]
m = m.merge(vendor, left_on="raw_id", right_on="Sample", validate="one_to_one")
assert len(m) == 700 and m["Clean Reads"].notna().all()
drop8 = excl_df[excl_df["contaminant_load_pct"] > 20].copy()

# ------------------------------------------------------------------ Downsampling & Non-host depth sensitivity (n=593)
h = m.drop_duplicates("unified_code", keep="first")
h = h[(h["age"] >= 22) & (h["age"] <= 63)].reset_index(drop=True)
assert len(h) == 593

X_obs = sp[h["sample_id"]].T.values / 100.0
ages = h["age"].values.astype(float)
cities = h["city_en"].values
log_clean = np.log10(h["reads_imp"].values)
log_micro = np.log10(h["microbial_pairs"].values)

# Match pref49 species names robustly
sp_names_clean = [s.replace("s__", "") for s in sp.index]
pref49_clean = [s.replace("s__", "") for s in pref49_raw]
pref49_idx = [sp_names_clean.index(s) for s in pref49_clean if s in sp_names_clean]
assert len(pref49_idx) == 49, f"Matched {len(pref49_idx)}/49"

pair_i, pair_j = [], []
for i in range(len(h)):
    for j in range(i + 1, len(h)):
        if cities[i] == cities[j] and abs(ages[i] - ages[j]) <= 5:
            pair_i.append(i)
            pair_j.append(j)
pair_i = np.array(pair_i)
pair_j = np.array(pair_j)
assert len(pair_i) == 9771


def fit_pair_contrast(mat, depth_vec, n_boot=999, seed=20261209):
    pres = (mat > 0).astype(float)
    jac_s = 1.0 - squareform(pdist(pres, metric="jaccard"))[pair_i, pair_j]
    logm = np.log(mat + 1e-5)
    clr = logm - logm.mean(axis=1, keepdims=True)
    ait_p = (squareform(pdist(clr, metric="euclidean")) / np.sqrt(mat.shape[1]))[pair_i, pair_j]

    df_p = pd.DataFrame({
        "mean_age": 0.5 * (ages[pair_i] + ages[pair_j]),
        "gap_age": np.abs(ages[pair_i] - ages[pair_j]),
        "mean_d": 0.5 * (depth_vec[pair_i] + depth_vec[pair_j]),
        "gap_d": np.abs(depth_vec[pair_i] - depth_vec[pair_j]),
        "city": cities[pair_i],
    })
    formula = "bs(mean_age, knots=(30,45,60), lower_bound=20, upper_bound=70, degree=3) + C(city) + gap_age + mean_d + gap_d"
    X_des = patsy.dmatrix(formula, df_p, return_type="dataframe")
    design_info = X_des.design_info
    Xv = X_des.values

    df60 = df_p.copy(); df60["mean_age"] = 60.0
    df30 = df_p.copy(); df30["mean_age"] = 30.0
    delta_vec = (
        np.asarray(patsy.build_design_matrices([design_info], df60)[0]) -
        np.asarray(patsy.build_design_matrices([design_info], df30)[0])
    ).mean(axis=0)

    b_j = np.linalg.lstsq(Xv, jac_s, rcond=None)[0]
    b_a = np.linalg.lstsq(Xv, ait_p, rcond=None)[0]
    est_j = float(delta_vec @ b_j)
    est_a = float(delta_vec @ b_a)

    rng = np.random.default_rng(seed)
    city_idx = {c: np.where(cities == c)[0] for c in np.unique(cities)}
    bj_boot = np.empty(n_boot)
    ba_boot = np.empty(n_boot)
    for b in range(n_boot):
        mult = np.zeros(len(h))
        for c, idx in city_idx.items():
            draw = rng.choice(idx, size=len(idx), replace=True)
            np.add.at(mult, draw, 1.0)
        w = mult[pair_i] * mult[pair_j]
        sw = np.sqrt(w)
        Xw = Xv * sw[:, None]
        # Solve both responses simultaneously via normal equations (much faster!)
        XtX = Xw.T @ Xw
        Xty = Xw.T @ np.column_stack([jac_s * sw, ait_p * sw])
        beta = np.linalg.solve(XtX, Xty)
        bj_boot[b] = float(delta_vec @ beta[:, 0])
        ba_boot[b] = float(delta_vec @ beta[:, 1])

    return (
        est_j, float(np.percentile(bj_boot, 2.5)), float(np.percentile(bj_boot, 97.5)),
        est_a, float(np.percentile(ba_boot, 2.5)), float(np.percentile(ba_boot, 97.5)),
    )


def downsample_mat(X, N_draws, seed=2026):
    rng = np.random.default_rng(seed)
    out = np.zeros_like(X)
    for i in range(X.shape[0]):
        p = X[i] / X[i].sum()
        cnt = rng.multinomial(N_draws, p)
        out[i] = cnt / float(N_draws)
    return out


scenarios = [
    ("Archived\nClean Reads", "Observed (Clean-Reads adjusted)", X_obs, log_clean),
    ("Observed\nnon-host depth", "Observed (Non-host microbial depth adjusted)", X_obs, log_micro),
    ("Downsampled\n1.5M draws", "Multinomial downsampled to 1.5M effective draws", downsample_mat(X_obs, 1_500_000, 101), log_micro),
    ("Downsampled\n100k eff. draws", "Multinomial downsampled to 100k effective draws", downsample_mat(X_obs, 100_000, 102), log_micro),
    ("Downsampled\n20k eff. draws", "Multinomial downsampled to 20k effective draws", downsample_mat(X_obs, 20_000, 103), log_micro),
]

scenarios.append(("Sample-linked\nClean Reads", "Observed (vendor Clean Reads linked by sequencing sample)", X_obs, np.log10(h["Clean Reads"].values)))
species_rows = []
sens_rows = []
slope_store = {}
for short_lbl, full_lbl, mat, dvec in scenarios:
    ej, jlo, jhi, ea, alo, ahi = fit_pair_contrast(mat, dvec, n_boot=999, seed=20261209)
    rich_vec = (mat > 0).sum(axis=1)
    r_rho, r_p = spearmanr(ages, rich_vec)

    # Check 49 preferential-gain species prevalence slopes (pp/decade)
    df_reg = pd.DataFrame({"age_dec": (ages - 45.0) / 10.0, "city": cities, "d": dvec})
    X_reg = patsy.dmatrix("age_dec + C(city) + d", df_reg, return_type="dataframe")
    slopes, pvals = [], []
    for idx in pref49_idx:
        y = (mat[:, idx] > 0).astype(float)
        if y.sum() >= 5 and (len(y) - y.sum()) >= 5:
            res = sm.OLS(y, X_reg).fit(cov_type="HC3")
            slopes.append(float(res.params["age_dec"]) * 100.0)
            pvals.append(float(res.pvalues["age_dec"]))
        else:
            slopes.append(np.nan)
            pvals.append(np.nan)
    slopes = np.array(slopes)
    pvals = np.array(pvals)
    evaluable = int(np.isfinite(slopes).sum())
    pos_n = int((slopes > 0).sum())
    sig_n = int(((slopes > 0) & (pvals < 0.05)).sum())
    slope_store[short_lbl] = slopes
    for name, slope, pval in zip(pref49_raw, slopes, pvals, strict=True):
        species_rows.append(dict(species=name, scenario=full_lbl, slope_pp_decade=slope, nominal_p=pval))

    sens_rows.append({
        "scenario": full_lbl,
        "short_label": short_lbl.replace("\n", " "),
        "n_women": 593,
        "n_pairs": 9771,
        "jaccard_age60_minus_30": round(ej, 5),
        "jaccard_ci_lo": round(jlo, 5),
        "jaccard_ci_hi": round(jhi, 5),
        "aitchison_age60_minus_30": round(ea, 4),
        "aitchison_ci_lo": round(alo, 4),
        "aitchison_ci_hi": round(ahi, 4),
        "richness_median": int(np.median(rich_vec)),
        "richness_age_spearman_rho": round(float(r_rho), 4),
        "richness_age_spearman_p": float(r_p),
        "pref49_evaluable": evaluable,
        "pref49_positive_slope": pos_n,
        "pref49_positive_p05": sig_n,
        "pref49_median_slope_pp_per_dec": round(float(np.nanmedian(slopes)), 2),
    })

sens_df = pd.DataFrame(sens_rows)
print(sens_df[["short_label", "jaccard_age60_minus_30", "aitchison_age60_minus_30", "pref49_positive_slope", "pref49_positive_p05", "pref49_median_slope_pp_per_dec"]].to_string(index=False))

sens_df.to_csv(OUT_TAB / "sensitivity.tsv", sep="\t", index=False)
pd.DataFrame(species_rows).to_csv(OUT_TAB / "s1f.tsv", sep="\t", index=False)
# ------------------------------------------------------------------ Plot Publication-Grade Figure S1
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

fig = plt.figure(figsize=(12.2, 8.8))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.44, wspace=0.44,
                       left=0.06, right=0.94, top=0.93, bottom=0.08)

city_order = ["Beijing", "Guangzhou", "Hangzhou", "Jinan", "Xi'an"]
city_colors = {
    "Beijing": "#2B5C8F",
    "Guangzhou": "#D95F02",
    "Hangzhou": "#1B9E77",
    "Jinan": "#7570B3",
    "Xi'an": "#C85A53",
}

def panel_label(ax, letter, x=-0.16, y=1.10):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=12.5, fontweight="bold", va="top", ha="left")

# --- Panel A: Age distribution by city (unique women, n=685) + harmonized 22-63 band + sample funnel note
axA = fig.add_subplot(gs[0, 0])
panel_label(axA, "A")
uniq_w = m.drop_duplicates("unified_code", keep="first")
axA.axhspan(22, 63, color="#E8F1F8", alpha=0.8, zorder=0, label="Harmonized window (22–63 y, n = 593)")
rng_j = np.random.default_rng(7)
for idx_c, c in enumerate(city_order):
    vals = uniq_w.loc[uniq_w["city_en"] == c, "age"].values
    jitter = rng_j.uniform(-0.18, 0.18, size=len(vals))
    axA.scatter(idx_c + jitter, vals, s=8, alpha=0.42, color=city_colors[c], edgecolors="none", zorder=2)
    bp = axA.boxplot([vals], positions=[idx_c], widths=0.42, patch_artist=True, showfliers=False, zorder=3,
                     boxprops=dict(facecolor="white", edgecolor=city_colors[c], linewidth=1.2, alpha=0.85),
                     medianprops=dict(color=city_colors[c], linewidth=1.8),
                     whiskerprops=dict(color=city_colors[c], linewidth=1.0),
                     capprops=dict(color=city_colors[c], linewidth=1.0))
axA.set_xticks(range(len(city_order)))
axA.set_xticklabels([f"{c}\n(n={int((uniq_w['city_en']==c).sum())})" for c in city_order], fontsize=7.0)
axA.set_ylabel("Participant age (years)")
axA.set_ylim(13, 77)
axA.set_title("Age coverage by city (685 women)", pad=8)
axA.text(0.02, 0.03, "728 profiled → 710 5-city → 700 QC-passed (8 contam, 2 excl.)",
         transform=axA.transAxes, fontsize=6.7, color="#333333",
         bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#CCCCCC", alpha=0.9))
axA.legend(loc="upper right", frameon=False, fontsize=7.0)

# --- Panel B: Sequencing QC by city (Non-host microbial pairs + Host rate & Q30 summary)
axB = fig.add_subplot(gs[0, 1])
panel_label(axB, "B")
for idx_c, c in enumerate(city_order):
    vals = m.loc[m["city_en"] == c, "microbial_pairs"].values / 1e6
    jitter = rng_j.uniform(-0.18, 0.18, size=len(vals))
    axB.scatter(idx_c + jitter, vals, s=8, alpha=0.40, color=city_colors[c], edgecolors="none", zorder=2)
    axB.boxplot([vals], positions=[idx_c], widths=0.42, patch_artist=True, showfliers=False, zorder=3,
                boxprops=dict(facecolor="white", edgecolor=city_colors[c], linewidth=1.2, alpha=0.85),
                medianprops=dict(color=city_colors[c], linewidth=1.8),
                whiskerprops=dict(color=city_colors[c], linewidth=1.0),
                capprops=dict(color=city_colors[c], linewidth=1.0))
axB.set_yscale("log")
axB.set_xticks(range(len(city_order)))
axB.set_xticklabels(city_order, fontsize=7.2)
axB.set_ylabel("Non-host microbial read pairs (millions)")
axB.set_ylim(1.0, 200)
axB.set_yticks([1.5, 5, 10, 25, 50, 100])
axB.set_yticklabels(["1.5", "5", "10", "25", "50", "100"])
axB.set_title("Non-host microbial depth by city", pad=8)
med_m = m["microbial_pairs"].median() / 1e6
iqr_lo, iqr_hi = m["microbial_pairs"].quantile([0.25, 0.75]) / 1e6
med_h = m["host_rate"].median() * 100
med_q30 = m["q30_rate"].median() * 100
axB.text(0.03, 0.96, f"Median: {med_m:.2f}M pairs (IQR {iqr_lo:.1f}–{iqr_hi:.1f}M)\nHost rate: {med_h:.1f}% | Q30: {med_q30:.1f}%",
         transform=axB.transAxes, va="top", fontsize=7.0, color="#222222",
         bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#CCCCCC", alpha=0.9))

# --- Panel C: Non-host microbial depth & Host rate vs Age (Age independence!)
axC = fig.add_subplot(gs[0, 2])
panel_label(axC, "C")
age_all = m["age"].values.astype(float)
mp_log = np.log10(m["microbial_pairs"].values / 1e6)
hr_pct = m["host_rate"].values * 100.0
r_mp, p_mp = spearmanr(age_all, m["microbial_pairs"].values)
r_hr, p_hr = spearmanr(age_all, hr_pct)

axC.scatter(age_all, m["microbial_pairs"].values / 1e6, s=10, alpha=0.35, color="#2B5C8F", edgecolors="none")
# OLS trend on log10 scale
coef_mp = np.polyfit(age_all, mp_log, 1)
xg = np.linspace(16, 72, 100)
axC.plot(xg, 10 ** np.polyval(coef_mp, xg), color="#1A3A5C", lw=2.0, label=f"Non-host pairs (ρ = {r_mp:+.3f}, P = {p_mp:.2f})")
axC.set_yscale("log")
axC.set_ylim(1.0, 200)
axC.set_yticks([1.5, 5, 10, 25, 50, 100])
axC.set_yticklabels(["1.5", "5", "10", "25", "50", "100"])
axC.set_xlabel("Participant age (years)")
axC.set_ylabel("Non-host microbial pairs (M)", color="#1A3A5C")
axC.set_title("Microbial depth & host rate vs. age", pad=8)

axC2 = axC.twinx()
axC2.spines["top"].set_visible(False)
coef_hr = np.polyfit(age_all, hr_pct, 1)
axC2.plot(xg, np.polyval(coef_hr, xg), color="#C85A53", lw=1.8, ls="--", label=f"Host rate % (ρ = {r_hr:+.3f}, P = {p_hr:.2f})")
axC2.set_ylabel("Human-genome alignment (%)", color="#C85A53")
axC2.set_ylim(50, 102)
axC2.tick_params(axis="y", colors="#C85A53")

# Combined legend
h1, l1 = axC.get_legend_handles_labels()
h2, l2 = axC2.get_legend_handles_labels()
axC.legend(h1 + h2, l1 + l2, loc="lower left", frameon=True, facecolor="white", framealpha=0.9, edgecolor="#CCCCCC", fontsize=6.8)

# --- Panel D: Reagent/water contamination audit (700 retained vs 8 excluded outliers)
axD = fig.add_subplot(gs[1, 0])
panel_label(axD, "D")
r_ct, p_ct = spearmanr(m["age"].values, m["contam_load_pct"].values)
axD.scatter(m["raw_mass_retained"], m["contam_load_pct"], s=14, alpha=0.45, color="#1B9E77", edgecolors="none",
            label=f"Retained (n = 700; max = 0.49%)\nvs. age: ρ = {r_ct:+.3f}, P = {p_ct:.2f}")
axD.scatter(drop8["retained_335_mass_pct"], drop8["contaminant_load_pct"], s=36, color="#D62728", marker="X",
            edgecolors="black", linewidths=0.4, zorder=5,
            label="Excluded contaminants (n = 8;\n67.4–97.0%; 5 HZ, 3 Xi'an)")
axD.axhline(20, color="#D62728", ls="--", lw=1.1, alpha=0.8)
axD.axvline(50, color="#D62728", ls="--", lw=1.1, alpha=0.8)
axD.fill_between([0, 50], 0, 105, color="#FDECEC", alpha=0.35, zorder=0)
axD.fill_between([50, 105], 20, 105, color="#FDECEC", alpha=0.35, zorder=0)
axD.text(53, 86, "Exclusion zone\n(>20% contam or\n<50% 335-sp. mass)", fontsize=6.7, color="#A61C1C", va="top")
axD.set_xlim(-3, 104)
axD.set_ylim(-4, 105)
axD.set_xlabel("Retained 335-species relative mass (%)")
axD.set_ylabel("Sum of 4 contaminant taxa (%)")
axD.set_title("Reagent/water contamination audit", pad=8)
axD.legend(loc="center left", bbox_to_anchor=(0.02, 0.48), frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CCCCCC", fontsize=6.7)

# --- Panel E: Community Jaccard & Aitchison contrasts under non-host depth & downsampling
axE = fig.add_subplot(gs[1, 1])
panel_label(axE, "E", x=-0.26, y=1.10)
y_pos = np.arange(len(sens_df))[::-1]
y_labels = [r.replace(" (", "\n(") if "\n" not in r else r for r in [s[0] for s in scenarios]]

# Dual-panel split inside gs[1,1] via subgridspec for clean separate x-axes!
axE.set_axis_off()
sub_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 1], wspace=0.14)
axE1 = fig.add_subplot(sub_gs[0, 0])
axE2 = fig.add_subplot(sub_gs[0, 1], sharey=axE1)

colors_e = ["#2B5C8F", "#1B9E77", "#E69F00", "#D55E00", "#CC79A7", "#53565A"]
for i, row in sens_df.iterrows():
    yp = y_pos[i]
    c = colors_e[i]
    axE1.errorbar(row["jaccard_age60_minus_30"], yp,
                  xerr=[[row["jaccard_age60_minus_30"] - row["jaccard_ci_lo"]], [row["jaccard_ci_hi"] - row["jaccard_age60_minus_30"]]],
                  fmt="o", color=c, ecolor=c, elinewidth=1.6, capsize=2.5, markersize=5)
    axE2.errorbar(row["aitchison_age60_minus_30"], yp,
                  xerr=[[row["aitchison_age60_minus_30"] - row["aitchison_ci_lo"]], [row["aitchison_ci_hi"] - row["aitchison_age60_minus_30"]]],
                  fmt="s", color=c, ecolor=c, elinewidth=1.6, capsize=2.5, markersize=5)

axE1.axvline(0, color="#888888", ls="--", lw=0.9)
axE2.axvline(0, color="#888888", ls="--", lw=0.9)
axE1.set_yticks(y_pos)
axE1.set_yticklabels([s[0] for s in scenarios], fontsize=6.8)
plt.setp(axE2.get_yticklabels(), visible=False)
axE1.set_xlabel("Jaccard Δ\n(age 60 − 30)", fontsize=7.8)
axE2.set_xlabel("Aitchison Δ\n(age 60 − 30)", fontsize=7.8)
axE1.set_xlim(-0.005, 0.13)
axE2.set_xlim(-0.02, 0.80)
axE1.set_title("Jaccard", fontsize=8.5, fontweight="bold")
axE2.set_title("Aitchison", fontsize=8.5, fontweight="bold")
axE.set_title("Depth & downsampling sensitivity", pad=18)

# --- Panel F: 49 preferential-gain species slopes: Clean-Reads adj vs Non-host depth & 20k downsampling
axF = fig.add_subplot(gs[1, 2])
panel_label(axF, "F")
s_base = slope_store[scenarios[0][0]]
s_micro = slope_store[scenarios[1][0]]
s_ds20 = slope_store[scenarios[4][0]]

axF.scatter(s_base, s_micro, s=26, alpha=0.80, color="#1B9E77", edgecolors="white", linewidths=0.4,
            label=f"Non-host depth adj. ({sens_df.loc[1,'pref49_positive_slope']}/49 pos., {sens_df.loc[1,'pref49_positive_p05']}/49 nominal P<0.05)")
axF.scatter(s_base, s_ds20, s=26, alpha=0.80, color="#D55E00", marker="^", edgecolors="white", linewidths=0.4,
            label=f"Downsampled 20k ({sens_df.loc[4,'pref49_positive_slope']}/49 pos., {sens_df.loc[4,'pref49_positive_p05']}/49 nominal P<0.05)")
lim_max = max(np.nanmax(s_base), np.nanmax(s_micro), np.nanmax(s_ds20)) + 1.5
axF.plot([0, lim_max], [0, lim_max], color="#666666", ls="--", lw=1.0, label="Identity (y = x)")
axF.axhline(0, color="#BBBBBB", ls=":", lw=0.8)
axF.axvline(0, color="#BBBBBB", ls=":", lw=0.8)
r_sm, _ = spearmanr(s_base, s_micro)
r_sd, _ = spearmanr(s_base, s_ds20)
axF.text(0.97, 0.05, f"Slope rank r:\nNon-host adj = {r_sm:.3f}\n20k downsamp = {r_sd:.3f}",
         transform=axF.transAxes, ha="right", va="bottom", fontsize=7.0,
         bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#CCCCCC", alpha=0.9))
axF.set_xlabel("Detection slope (pp/decade, archived depth)")
axF.set_ylabel("Sensitivity slope (pp/decade)")
axF.set_title("Detection slopes in 49 selected species", pad=8)
axF.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.9, edgecolor="#CCCCCC", fontsize=6.7)

pdf_out = os.path.join(OUT_FIG, "Figure_S1_v0.2.pdf")
fig.savefig(pdf_out, dpi=300)
plt.close(fig)
