"""Check completed refits against the frozen inputs, preserving both copies."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PLOTS = ROOT / "data/plot_v0.20"
cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("--results", type=Path, default=ROOT/"results/analysis_v0.20")
cli.add_argument("--require-all", action="store_true", help="Fail if any result is missing")
out = cli.parse_args()
count = 0
missing = []


def read(relative):
    global count
    path = out.results / relative
    if not path.exists():
        missing.append(relative)
        return None
    count += 1
    return pd.read_table(path)


for table in [
    "Fig1/community/community_curves.tsv",
    "Fig3/MAM_city_depth_species_null.tsv", "Fig3/Taxon_group_summary.tsv",
    "Fig4/decomposition/curated_species_contributions.tsv",
    *["Fig4/categories/" + table + ".tsv" for table in
      ["all_species_class_changes","class_age_effects","class_heatmap","class_skin_associations",
       "selected_species_all_classes","taxon_group_contributions"]],
    "Fig5/display_models.tsv",
]:
    new = read(table)
    if new is None:
        continue
    old = pd.read_table(PLOTS / table.split('/')[0] / Path(table).name)
    pd.testing.assert_frame_equal(new, old, check_dtype=False, atol=1e-8, rtol=1e-6)
    print("PASS", table)

for path, label in [("Fig2/species_age.tsv", "figure2_pattern"), ("Fig4/pw_centered.tsv", "category")]:
    new = read(path)
    if new is None:
        continue
    old = pd.read_table(PLOTS / path)
    assert new.iloc[:, 0].equals(old.iloc[:, 0])
    cols = [c for c in old if "_coef" in c or c=="ab_effect"]
    np.testing.assert_allclose(new[cols],old[cols],rtol=1e-6,atol=1e-8,equal_nan=True)
    changes = (new[label] != old[label]).sum()
    print(path, len(old), "features,", changes, "changed categories")
    for marker in ["_p", "_q"]:
        cols = [c for c in old if c.startswith(("pv"+marker, "ab"+marker))]
        print("Maximum absolute change", marker[1:], (old[cols]-new[cols]).abs().max().max())
    if changes:
        raise SystemExit("Inspect the refit against the frozen classification")

a = read("Supplementary/allocation.tsv")
if a is not None:
    a = a.set_index(["women", "mode"])
    for key, expected in [
        ((593,"free"),   [.533,.564,-.031,-.080,.023]),
        ((593,"fix_CA"), [.533,.616,-.083,-.131,-.033]),
        ((287,"free"),   [.733,.699, .034,-.060,.117]),
        ((287,"fix_CA"), [.733,.768,-.035,-.123,.043]),
    ]:
        vals = a.loc[key,["observed","expected","excess","boot_lo","boot_hi"]]
        np.testing.assert_allclose(vals.to_numpy(dtype=float),expected,rtol=0,atol=.000501)
    print("PASS Supplementary Note, four full-depth contrasts")

print(count, "files checked,", len(missing), "missing")
if count == 0 or (missing and out.require_all):
    raise SystemExit("Missing outputs: " + ", ".join(missing))
