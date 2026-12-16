"""Count gains and losses by the preassigned habitat class."""
from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parents[2]
out = root/'results/analysis_v0.20/Fig3'
a = pd.read_table(out/'MAM_city_depth_species_null.tsv').query('eligible').copy()
groups = pd.read_table(root/'data/plot_v0.20/Fig3/taxon_group_definitions.tsv').set_index('species').final_class
a['taxon_group'] = a.species.map(groups)
assert a.taxon_group.notna().all()
a['age_increase'] = (a.observed > 0) & (a.q_age < .05)
flags = ['age_increase', 'preferential_increase', 'preferential_decrease']
g = a.groupby(['cohort','taxon_group']).agg(tested=('species','size'), **{k:(k,'sum') for k in flags})
g.to_csv(out/'Taxon_group_summary.tsv',sep='\t')
print(g.sum())
