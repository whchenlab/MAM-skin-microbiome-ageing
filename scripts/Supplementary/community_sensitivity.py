"""Plot the 40 MAM sensitivity contrasts supplied in Supplementary Table S2b."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

source = Path(__file__).resolve().parent
root = source.parents[1]
table = pd.read_csv(root/'data/Supplementary/community_sensitivity.tsv', sep='\t')
out = root/'results/Supplementary'
out.mkdir(parents=True, exist_ok=True)
table = table.loc[table['cohort'].eq('MAM')].copy()
assert len(table) == 40 and set(table.cohort) == {'MAM'}
plt.rcParams.update({'pdf.fonttype':42, 'font.size':10, 'axes.spines.right':False, 'axes.spines.top':False})
fig, axes = plt.subplots(2, 2, figsize=(9, 6), constrained_layout=True)
for row, layer in enumerate(['Taxonomic','Functional']):
    for col, metric in enumerate(['Jaccard similarity','Aitchison RMS']):
        ax = axes[row,col]
        subset = table[(table.layer == layer) & (table.metric == metric)]
        for i,(eps, group) in enumerate(subset.groupby('epsilon')):
            group = group.sort_values('cutoff')
            offset = (i-1)*0.15 if col else 0
            pos = np.arange(len(group)) + offset
            ax.errorbar(pos, group.delta, yerr=[group.delta-group.simultaneous_lo,group.simultaneous_hi-group.delta],
                        capsize=3, fmt=['o','s','^'][i], color=['#265078','#177D72','#A04B2B'][i], label=f'{eps:.0e}')
        ax.axhline(0,color='#888888',lw=0.8,ls='--')
        ax.set_xticks(np.arange(5), [f'{x*100:g}' for x in sorted(subset.cutoff.unique())])
        ax.set_title(f'{chr(65+row*2+col)}   {layer} · {metric}',loc='left',fontsize=11)
        ax.set_ylabel('Change from age 30 to 60')
        ax.set_xlabel('Abundance cutoff (%)')
        if row==0 and col:
            ax.legend(title='Pseudocount',frameon=False,ncol=3,fontsize=8,loc='best')
fig.savefig(out/'Figure_S2_part1.pdf')
