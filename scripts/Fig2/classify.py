"""Add detection and abundance directions for the annotated species panel."""
from pathlib import Path
import os
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[2]
out = Path(os.environ['MAM_RESULTS_DIR']) / 'Fig2'
t = pd.read_table(root/'data/plot_v0.20/Fig2/species_age.tsv', index_col='feature',
                  usecols=['feature','taxon_group','prevalence'])
a = pd.read_table(out/'maaslin3/hbn_maaslin3_age.tsv', index_col='feature').loc[t.index].join(t)
pv=a.pv_q_A<=.05;ab=a.ab_q_A<=.05;up=a.pv_coef_A>0;au=a.ab_coef_A>0
a['category']=np.select([pv&ab,pv,ab],['Both','Prevalence only','Abundance only'],'Neither')
a['figure2_pattern']=np.select([pv&ab&up&au,pv&ab&~up&~au,pv&ab,pv&up,pv,ab&au,ab],['Both increase','Both decrease','Opposite directions','Prevalence increase only','Prevalence decrease only','Abundance increase only','Abundance decrease only'],'Neither')
a.to_csv(out/'species_age.tsv', sep='\t')
print(a.figure2_pattern.value_counts())
