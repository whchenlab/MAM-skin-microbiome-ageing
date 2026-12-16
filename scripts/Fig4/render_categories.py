"""Combined species heatmap and directional overlap decomposition; no model refitting."""
from pathlib import Path
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
ROOT=Path(__file__).resolve().parents[2]
O=ROOT/'data/plot_v0.20/Fig4'
OUT=ROOT/'results/v0.20'
OUT.mkdir(parents=True,exist_ok=True)
x=pd.read_csv(O/'all_species_class_changes.tsv',sep='\t')
s=pd.read_csv(O/'selected_species_all_classes.tsv',sep='\t')
classes=x.functional_class.unique().tolist()
short=['Polyamine syn.','Polyamine deg.','NAD syn./salv.','Ubiquinol syn.','Menaquinol syn.','Trp synthesis','Trp degradation','Butanoate prod.','Propanoate prod.','GSH detox.','Ectoine syn.','FA synthesis','FA degradation','Heme/tetrapyr.']
N=len(classes)
order=s.groupby('species').magnitude.sum().sort_values(ascending=False).index.tolist()
meta=s.drop_duplicates('species').set_index('species')
pal={'C. acnes':'#BC3C29','Host-related':'#1C8090','Oral':'#E88928','Environmental':'#AAA315','Urogenital':'#80328F','Gut':'#3F72B5','Uncertain':'#969696','Unresolved':'#B8B8B8'}
mat=s.pivot(index='functional_class',columns='species',values='signed_named_gross_pct').reindex(index=classes,columns=order)
q=s.pivot(index='functional_class',columns='species',values='q_global').reindex(index=classes,columns=order)
def label(sp):
 r=meta.loc[sp];name=sp.removeprefix('s__').replace('_',' ')
 if not name.startswith('GGB') and name!='Hyphomicrobiales bacterium':
  p=name.split(' ');name=p[0][0]+'. '+' '.join(p[1:])
 ab=r.figure2_ab_q<.05;pv=r.figure2_pv_q<.05
 symbol='●' if ab and pv else '○' if pv else '△' if ab else '–'
 if sp=='s__Cutibacterium_acnes':symbol='◇'
 elif r.figure2_pattern=='Not in Figure 2 tests':symbol='×'
 return symbol+'  '+name
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.lines import Line2D
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11.08,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(1,6,figsize=(20.9,7.4),gridspec_kw={'width_ratios':[1.45,1.05,1.70,5.70,1.70,1.70],'wspace':.10})
fig.subplots_adjust(left=.075,right=.925,top=.89,bottom=.45)
hax,eax,tax,a,b,skinax=axes
for ax in axes:
 ax.set_ylim(N-.5,-.5);ax.set_yticks([]);ax.spines['left'].set_visible(False)
h=pd.read_csv(O/'class_heatmap.tsv',sep='\t')
e=pd.read_csv(O/'class_age_effects.tsv',sep='\t')
bins=h.age_bin.unique().tolist();hm=h.pivot(index='label',columns='age_bin',values='zmean').reindex(index=classes,columns=bins)
him=hax.imshow(hm,aspect='auto',cmap='RdBu_r',vmin=-1.2,vmax=1.2)
hax.set_yticks(range(N),short);hax.set_xticks(range(6),[v.replace('–','–\n') for v in bins],fontsize=10);hax.set_xlabel('Age group (years)');hax.set_title('Age trajectory',fontsize=12.67,pad=15)
for model,off,col,fill in [('City + depth',-.13,'#3C5488','#3C5488'),('+ C. acnes share',.13,'#E64B35','white')]:
 v=e[e.model==model].set_index('label').reindex(classes)
 eax.errorbar(v.beta,np.arange(N)+off,xerr=[v.beta-v.lo,v.hi-v.beta],fmt='o',color=col,mfc=fill,ms=4.2,lw=1.7,mew=1.3)
eax.axvline(0,color='.7',ls='--',lw=.7);eax.set_xlim(-.5,.5);eax.set_xticks([-.4,0,.4]);eax.set_xlabel('Age effect\n(SD / 10 y)');eax.set_title('Adjusted effect',fontsize=12.67,pad=15)
# Symmetric discrete bins reveal small contributions without changing estimates.
edges=[-100,-50,-20,-10,-5,-1,1,5,10,20,50,100]
cm=ListedColormap(['#053061','#2166ac','#4393c3','#92c5de','#d1e5f0','#f7f7f7','#fddbc7','#f4a582','#d6604d','#b2182b','#67001f'])
cm.set_bad("#e7e7e7")
norm=BoundaryNorm(edges,cm.N)
im=a.imshow(mat,cmap=cm,norm=norm,aspect='auto')
a.set_xticks(range(len(order)),[label(sp) for sp in order],rotation=30,ha='right',rotation_mode='anchor',fontstyle='italic',fontsize=11.08)
for tick,sp in zip(a.get_xticklabels(),order):
 tick.set_color(pal.get('C. acnes' if sp=='s__Cutibacterium_acnes' else meta.loc[sp].taxon_group,'#969696'))
a.set_xticks(np.arange(-.5,len(order),1),minor=True);a.set_yticks(np.arange(-.5,N,1),minor=True);a.grid(which='minor',color='white',lw=.4);a.tick_params(which='minor',length=0)
for iy,c in enumerate(classes):
 if mat.loc[c].isna().all():a.text((len(order)-1)/2,iy,'No named-species attribution',ha='center',va='center',fontsize=9,color='.4')
 for ix,sp in enumerate(order):
  v=mat.loc[c,sp];star='*' if q.loc[c,sp]<.05 else ''
  if abs(v)>=1:a.text(ix,iy,f'{v:+.0f}'+star,ha='center',va='center',fontsize=8.7,color='white' if abs(v)>=10 else '#222222')
  elif star:a.text(ix,iy,star,ha='center',va='center',fontsize=11.08)
a.set_title('Leading species contributions',fontsize=12.67,pad=15)
# Taxon-group decomposition and Figure 2 overlap use the same gross-change denominator.
x['gain']=x.delta_pp.clip(lower=0);x['loss']=-x.delta_pp.clip(upper=0)
gross=x.groupby('functional_class').delta_pp.apply(lambda v:v.abs().sum()).reindex(classes)
def category(r):
 if r.species=='s__Cutibacterium_acnes':return 'C. acnes reference'
 if not r.species.startswith('s__'):return r.species.capitalize()
 if r.figure2_pattern=='Not in Figure 2 tests':return 'Not tested'
 positive=(r.figure2_ab_q<.05 and r.figure2_ab_coef>0) or (r.figure2_pv_q<.05 and r.figure2_pv_coef>0)
 negative=(r.figure2_ab_q<.05 and r.figure2_ab_coef<0) or (r.figure2_pv_q<.05 and r.figure2_pv_coef<0)
 if positive and negative:return 'Mixed directions'
 if positive:return 'Increasing species'
 if negative:return 'Decreasing species'
 return 'Neither significant'
x['category']=x.apply(category,axis=1)
grouped=pd.read_csv(O/'taxon_group_contributions.tsv',sep='\t')
groups=['C. acnes','Host-related','Oral','Environmental','Urogenital','Gut','Uncertain','Other named species','Unclassified','Unattributed']
gcols=['#BC3C29','#1C8090','#E88928','#AAA315','#80328F','#3F72B5','#969696','#D3B786','#626262','#BDBDBD']
cats=['C. acnes reference','Increasing species','Decreasing species','Mixed directions','Neither significant','Not tested','Unclassified','Unattributed'];cols=['#BC3C29','#7B6BB0','#45B8AC','#D99BCB','#B8C2CC','#E3CFAD','#626262','#BDBDBD']
for ax,keys,colors,mode in [(tax,groups,gcols,'taxon'),(b,cats,cols,'overlap')]:
 pos=np.zeros(N);neg=np.zeros(N)
 for key,col in zip(keys,colors):
  if mode=='taxon':v=grouped[grouped.taxon_group==key].groupby('functional_class')[['gain_pp','loss_pp']].sum().rename(columns={'gain_pp':'gain','loss_pp':'loss'})
  else:v=x[x.category==key].groupby('functional_class')[['gain','loss']].sum()
  v=v.reindex(classes,fill_value=0).div(gross,axis=0)*100
  ax.barh(range(N),v.gain,left=pos,color=col,height=.65);ax.barh(range(N),-v.loss,left=-neg,color=col,height=.65);pos+=v.gain;neg+=v.loss
 assert np.allclose(pos+neg,100)
 ax.axvline(0,color='.35',lw=.7);ax.set_xlim(-float(neg.max())-2,float(pos.max())+2);ax.set_xticks([v for v in [-100,-50,0,50,100] if -float(neg.max())-2 <= v <= float(pos.max())+2]);ax.set_xlabel('Gross change (%)\n← Losses       Gains →')
tax.set_title('Taxon-group\ncontributions',fontsize=12.67,pad=15);b.set_title('Differential species\ncontribution',fontsize=12.67,pad=15)
# Figure 3G: same adjusted estimates and global 108-test correction.
skin=pd.read_csv(O/'class_skin_associations.tsv',sep='\t')
skin=skin[skin.model=='+ Richness + C. acnes']
ph=['sebum_forehead','hydration_face','tewl_face','elasticity_R2_face','visia_porphyrins_FractionalArea','visia_wrinkles_FractionalArea']
sm=skin.pivot(index='label',columns='phenotype',values='beta').reindex(index=classes,columns=ph)
sq=skin.pivot(index='label',columns='phenotype',values='q').reindex(index=classes,columns=ph)
sim=skinax.imshow(sm,cmap='RdBu_r',vmin=-.45,vmax=.45,aspect='auto')
skinax.set_xticks(range(6),['Sebum','Hydration','TEWL','Elasticity','Porphyrins','Wrinkles'],rotation=30,ha='right',rotation_mode='anchor',fontsize=11.08)
skinax.set_title('Skin associations',fontsize=12.67,pad=15)
for iy in range(N):
 for ix in range(6):
  if sq.iloc[iy,ix]<.05:skinax.plot(ix,iy,'o',color='black',ms=2.3)
skinax.set_xticks(np.arange(-.5,6,1),minor=True);skinax.set_yticks(np.arange(-.5,N,1),minor=True);skinax.grid(which='minor',color='white',lw=.4);skinax.tick_params(which='minor',length=0)
# Repeat pathway labels at the outer right edge.
skinax.set_yticks(range(N),short)
skinax.yaxis.tick_right()
skinax.tick_params(axis='y',length=0,pad=5,labelsize=11.08)
# All legends start at a common horizontal baseline.
legend_top=.25
for ax,mappable,ticks,title in [(hax,him,[-1,0,1],'Abundance (z)'),(a,im,edges,'Signed share of named-species gross change (%)'),(skinax,sim,[-.4,0,.4],'Adjusted association\n(rank SD)')]:
 p=ax.get_position();pad=p.width*.06
 cb=fig.colorbar(mappable,cax=fig.add_axes([p.x0+pad,legend_top-.023,p.width-2*pad,.023]),orientation='horizontal',ticks=ticks,spacing='uniform')
 cb.ax.tick_params(labelsize=11.08);cb.set_label(title,fontsize=11.08)
p=eax.get_position()
fig.legend(handles=[Line2D([],[],color='#3C5488',marker='o',ms=3,label='City + depth'),Line2D([],[],color='#E64B35',marker='o',mfc='white',ms=3,label=r'+ $\it{C.\ acnes}$'+'\nshare')],loc='upper left',bbox_to_anchor=(p.x0,legend_top),borderaxespad=0,frameon=False,fontsize=11.08)
p=tax.get_position()
fig.legend(handles=[Patch(color=co,label=r'$\it{C.\ acnes}$' if g=='C. acnes' else g) for g,co in zip(groups,gcols)],bbox_to_anchor=(.075,.13),loc='upper left',borderaxespad=0,ncol=3,frameon=False,fontsize=11.08,handlelength=1,columnspacing=.8)
p=b.get_position()
fig.legend(handles=[Patch(color=co,label=r'$\it{C.\ acnes}$ reference' if g=='C. acnes reference' else g) for g,co in zip(cats,cols)],bbox_to_anchor=(p.x0,legend_top),loc='upper left',borderaxespad=0,frameon=False,fontsize=11.08,handlelength=1)
# Retain symbol keys as a compact legend, without explanatory footer prose.
p=a.get_position()
handles=[Line2D([],[],marker=m,color='.3',mfc=fill,ls='',ms=4,label=lab) for m,fill,lab in [('o','.3','Both'),('o','white','Prevalence only'),('^','white','Abundance only'),('_','.3','Neither significant'),('x','.3','Not tested'),('D','white','Reference')]]
fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(p.x0+p.width/2,.16),ncol=3,frameon=False,fontsize=11.08,columnspacing=1)
# Panel groups: H = strips 1–3; I = strips 4–5; J = strip 6.
for letter,ax in [('I',hax),('J',a),('K',skinax)]:
 p=ax.get_position();fig.text(p.x0-.012,.965,letter,fontsize=19,weight='bold',ha='left',va='top')
fig.savefig(OUT/'row3.pdf',facecolor='white')
