"""Center abundance coefficients at the fitted median for annotated pathways."""
from pathlib import Path
import os
import pandas as pd
import numpy as np

root = Path(__file__).resolve().parents[2]
out = Path(os.environ['MAM_RESULTS_DIR']) / 'Fig4'
r = out/'maaslin3'
groups = pd.read_table(root/'data/plot_v0.20/Fig4/pw_centered.tsv',index_col='pathway',
                       usecols=['pathway','group','prevalence'])
w = pd.read_table(r/'hbn_func_maaslin3_age.tsv',index_col='pathway').loc[groups.index].join(groups)
age = pd.read_table(r/'_funcmaaslin3_P/all_results.tsv')
aa = age.query('metadata=="age_dec" & model=="abundance"').set_index('feature')
w['ab_effect'] = w.ab_coef - aa.null_hypothesis
pv, ab = w.pv_q <= .05, w.ab_q <= .05
w['category'] = np.select([pv & ab, pv, ab], ['Both','Prevalence only','Abundance only'], 'Neither')
w.to_csv(out/'pw_centered.tsv', sep='\t')
print(w.category.value_counts())
