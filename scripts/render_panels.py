import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as mt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch,Rectangle
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data/plot_v0.20'
OUT = ROOT / 'results/v0.20'
OUT.mkdir(parents=True, exist_ok=True)
parser = argparse.ArgumentParser(description='Render updated panels for Figures 1, 2 and 4')
parser.add_argument('figure', type=int, choices=(1, 2, 4))
number = parser.parse_args().figure

mpl.rcParams.update({'font.family':'Liberation Sans','font.size':8,'pdf.fonttype':42,'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.7,'xtick.major.width':.5,'ytick.major.width':.5,'xtick.major.size':2.4,'ytick.major.size':2.4,'xtick.major.pad':2,'ytick.major.pad':2,'axes.labelpad':2,'axes.labelsize':8.8,'legend.frameon':False,'axes.unicode_minus':True})
blue,red,green='#3C5488','#E64B35','#00A087'
pal={'acnes':'#BC3C29','Host-related':'#1C8090','Oral':'#E88928','Environmental':'#AAA315','Urogenital':'#80328F','Gut':'#3F72B5','Uncertain':'#969696','Unresolved':'#B8B8B8'}
cm=mpl.cm.plasma;norm=mpl.colors.Normalize(16,72)
def start(n):
 global F,W,H
 W,H,w={1:(800,800,864),2:(607,800,864),4:(772,800,950.4)}[n]
 F=plt.figure(figsize=(w/72,H/W*w/72))
def ax(l,t,r,b):return F.add_axes([l/W,1-b/H,(r-l)/W,(b-t)/H])
def txt(x,y,s,size=8,**kw):return F.text(x/W,1-y/H,s,fontsize=size,fontfamily='DejaVu Sans' if any(z in s for z in '△◯○●') else 'Liberation Sans',**kw)
def tag(x,y,s):txt(x,y,s,13 if W!=607 else 12,weight='bold',va='top')
def save(n):F.savefig(OUT/('layers%d.pdf'%n));plt.close(F)
def agebar(x,y):
 cb=F.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cm),cax=ax(x,y,x+46,y+5),orientation='horizontal',ticks=[20,40,60]);cb.outline.set_visible(False);cb.ax.tick_params(labelsize=7,length=0)
 txt(x-4,y+5,'Age (years)',8,ha='right')
def curves(n,bc,jt):
 dat=pd.read_table(DATA/'Fig1/community_curves.tsv');dat=dat[(dat.cohort=='MAM')&(dat.layer==('Taxonomic' if n==1 else 'Functional'))&(dat.adjustment=='City + depth')]
 for k,sc in enumerate(['All contributions','C. acnes excluded']):
  sub=dat[dat.scenario==sc];b=sub[sub.metric=='Bray-Curtis'];col=[blue,red][k]
  bc.plot(b.age,b.estimate,c=col,lw=1.45,ls=['-',(0,(7,3))][k]);bc.fill_between(b.age,b.lo,b.hi,color=col,alpha=.15,lw=0)
  j=sub[sub.metric=='Jaccard similarity'].set_index('age');v=sub[sub.metric=='Aitchison RMS'].set_index('age')
  for z in range(25,60,1+k):
   jt.plot(j.estimate.loc[z:z+1],v.estimate.loc[z:z+1],lw=1.8,c=cm(norm(z)),solid_capstyle='butt',zorder=3)
  for z in ([30,45,60] if n==1 else [25,30,45,60]):
   x,y=j.estimate.at[z],v.estimate.at[z]
   jt.plot([j.lo.at[z],j.hi.at[z]],[y,y],color='.69',lw=.65);jt.plot([x,x],[v.lo.at[z],v.hi.at[z]],color='.69',lw=.65)
   jt.plot(x,y,marker=['o','^'][k],ms=5.3,mew=1,mfc='white',mec=cm(norm(z)),zorder=5)
   shifts=([[(4,6),(-20,-10),(-16,-10)],[(-17,-11),(-19,-11),(-17,-10)]] if n==1 else [[(-12,7),(-19,-8),(-16,-10),(4,-8)],[(4,4),(-18,-6),(2,8),(5,0)]])
   jt.annotate(str(z)+' y',(x,y),xytext=shifts[k][([30,45,60] if n==1 else [25,30,45,60]).index(z)],textcoords='offset points',fontsize=7 if n==1 else 6.6)
 bc.set(xlabel='Age (years)',xticks=[25,35,45,55,65] if n==4 else [30,45,60],ylabel='Bray–Curtis dissimilarity' if n==1 else 'Bray–Curtis dissimilarity\n(between-woman, 95% CI)')
 jt.set(xlabel='Jaccard similarity' if n==1 else 'Pathway Jaccard similarity\n(adjusted within-age pairs)',ylabel='Aitchison distance (RMS CLR)' if n==1 else 'Pathway Aitchison distance\n(RMS CLR, adjusted)')
 if n==4:
  for a0 in [bc,jt]:
   a0.grid(True,color='.89',lw=.55);a0.set_axisbelow(True);a0.tick_params(labelsize=7);a0.xaxis.label.set_size(7.7);a0.yaxis.label.set_size(7.7)
  jt.xaxis.set_major_locator(mt.MaxNLocator(4));bc.set_xlim(23,62);bc.xaxis.set_ticks([25,35,45,55]);bc.yaxis.set_major_locator(mt.MultipleLocator(.05))
 else:jt.xaxis.set_major_locator(mt.MaxNLocator(5));jt.yaxis.set_major_locator(mt.MultipleLocator(.25))
if number == 1:
 start(1)
 curves(1,ax(594,297,793,472),ax(38,558,326,763))
 tag(6,501,'F');tag(336,501,'G');tag(552,501,'H');agebar(169,515);agebar(677,515)
 for x,k in [(82,0),(227,1)]:
  A=ax(x-55,539,x-25,548);A.plot([0,1],[.5,.5],lw=.8,color='k',ls='--' if k else '-');A.plot(.5,.5,marker='^' if k else 'o',ms=3,mfc='white',mec='k',mew=.6);A.axis('off');txt(x-21,546,['All species',r'$\it{C.\ acnes}$ excluded'][k],7.4)
 txt(435,529,'Age 60 − 30, adjusted, 95% CI',8.4,ha='center')
 geo=pd.read_table(DATA/'Fig1/geography.tsv').query('primary & cohort=="MAM" & layer=="Taxonomic"')
 for k,metric in enumerate(['Jaccard','Aitchison']):
  A=ax(375,550+123*k,542,640+123*k);t=geo[geo.metric==metric].set_index('type').loc[['Between','Within']]
  A.axvline(0,color='.52',lw=.7,ls='--');A.errorbar(t.effect,[0,1],xerr=[t.effect-t.lo,t.hi-t.effect],fmt='o',ms=4,color=blue,capsize=2,lw=1)
  A.set(yticks=[0,1],yticklabels=['Between','Within'],ylim=(-.6,1.6),xlim=(-.055,.99) if k else (-.007,.145),xlabel='Change in '+('Aitchison distance' if k else 'Jaccard similarity'))
  A.tick_params(axis='y',length=0);A.set_xticks([0,.5,1] if k else [0,.05,.10])
 A=ax(603,546,769,667);pc=pd.read_table(DATA/'Fig1/ordination_plot.tsv');A.scatter(pc['1'],pc['2'],c=pc[['red','green','blue']].to_numpy(),s=6.6,lw=0,alpha=.85)
 A.set(xlabel='Robust Aitchison axis 1',ylabel='Robust Aitchison axis 2',xticks=[-2,0,2,4,6],yticks=[-2,0,2,4])
 A=ax(609,709,786,771);rd=pd.read_table(DATA/'Fig1/rda_FALSE.tsv')
 for k,c in enumerate([blue,red]):
  t=rd[rd.fit==['all','noCA'][k]];y=np.array([2,1,0])+(k-.5)*.32
  A.scatter(t.pct,y,s=13,color=c,lw=0)
  for x,y0 in zip(t.pct,y):A.text(x+.27,y0,'%.1f'%x,va='center',fontsize=7,color=c)
 A.set(xlim=(0,14),ylim=(-.54,2.54),yticks=[0,1,2],yticklabels=['Read depth','City','Age'],xlabel='Unique variation explained (%)',xticks=[0,5,10]);A.tick_params(labelsize=7)
 save(1)

def scatter(A,b,pw):
 A.axhline(0,color='.60',lw=.65);A.axvline(0,color='.60',lw=.65)
 shapes={'Both':'o','Prevalence only':'o','Abundance only':'^','Neither':'.'}
 for cat in ['Neither','Prevalence only','Abundance only','Both']:
  if cat=='Neither' and not pw:continue
  m=b[b.category==cat];c=m.group.map(pal);filled=cat in ['Both','Neither']
  A.scatter(m.pv_coef,m.ab_effect,marker=shapes[cat],s=(2+np.sqrt(m.prevalence)*.64)**2 if cat!='Neither' else 8,facecolors=c if filled else 'none',edgecolor='none' if filled else c,lw=.75,alpha=.94 if cat!='Neither' else .5)
 if pw:
  A.set(xlabel='Prevalence effect\n(log-odds per 10 years)',ylabel='Abundance effect relative to median\n(log2 abundance per 10 years)',xticks=[-.5,0,.5],yticks=[-.5,-.25,0,.25],xlim=(-.52,.84))
  A.tick_params(labelsize=7.2)
  handles=[Line2D([],[],ls='',marker='o',color=v,ms=4,mew=0,label=k if k!='Host-related' else 'Other host-related') for k,v in pal.items()]
  handles[0].set_label(r'$\it{C.\ acnes}$')
  A.legend(handles=handles,loc='upper left',bbox_to_anchor=(1.01,.78),title='Dominant named\ncontributor',title_fontsize=6.9,fontsize=6.7,labelspacing=.15,borderpad=0,handlelength=.8,handletextpad=.35,alignment='left')
  txt(320,378,'Prevalence (%)',6.9)
  for i,f in enumerate([25,50,75]):
   txt(321,386+6*i,'●',5+i*.7);txt(330,386+6*i,str(f),6.6)
  txt(320,406,'Age association',6.9)
  for i,v in enumerate(['●   Both','○   Prevalence only','△   Abundance only','·    Neither']):txt(321,413+6*i,v,6.6)
 else:
  A.set(xlim=(-.56,1.16),ylim=(-.69,1.12),xticks=[-.5,0,.5,1],yticks=[-.5,0,.5,1],xlabel='Prevalence change (log-odds per decade)',ylabel='Abundance change (log₂ fold change per decade)')
  for key,xy in [('Psychrobacter_sanguinis',(-75,6)),('Streptococcus_sinensis',(-87,0)),('Rothia_terrae',(8,-1)),('Moraxella_osloensis',(2,22)),('Kaistella_haifensis',(-12,-17))]:
   m=b.loc['s__'+key];A.annotate(key.replace('_',' '),(m.pv_coef,m.ab_effect),xytext=xy,textcoords='offset points',fontsize=7.4,fontstyle='italic',arrowprops={'arrowstyle':'-','color':'0.3','lw':.5})
  txt(99,242,'●   Both        △   Abundance only        ○   Prevalence only',7.9)
  txt(99,251,'Overall prevalence (%)',7.6)
  for k,f in enumerate([25,50,75]):
   txt(163+24*k,251,'○',7+2*k);txt(172+24*k,251,str(f),7.4)
def bars(A,b,pw):
 p=b.pv_coef>0;u=b.ab_effect>0;both=b.category=='Both';pre=b.category=='Prevalence only';ab=b.category=='Abundance only'
 labs=['Prevalence only','Abundance only','Both: P↑ A↑','Both: P↓ A↓','Both: P↑ A↓','Both: P↓ A↑']
 masks=[(pre,p),(ab,u),(both&p&u,p),(both&~p&~u,p),(both&p&~u,p),(both&~p&u,p)]
 if not pw:
  ix=[2,3,4,5,1,0];labs=['P↑ A↑','P↓ A↓','P↑ A↓','P↓ A↑','Abundance','Prevalence'];masks=[masks[i] for i in ix]
 table=[]
 for i,(mask,pos) in enumerate(masks):
  for sign in [1,-1]:
   sub=b[mask&(pos if sign==1 else ~pos)];left=0
   for g,c in pal.items():
    count=(sub.group==g).sum();table.append((labs[i],g,sign,count))
    if count:A.barh(i,sign*count,left=left,color=c,height=.68);left+=sign*count
   if left:A.text(left+sign*(3 if pw else 2),i,str(abs(left)),fontsize=7.3,ha='left' if sign==1 else 'right',va='center')
  if not mask.sum():A.text(2,i,'0',va='center',fontsize=7.3)
 pd.DataFrame(table,columns=['direction','group','side','count']).to_csv(str(OUT/'directions')+str(4 if pw else 2)+'.tsv',sep='\t',index=False)
 A.axvline(0,lw=.65,color='.3');A.set(yticks=np.arange(6),yticklabels=labs,ylim=(5.57,-.57),xlim=(-113,250) if pw else (-19,206),xlabel='Number of '+('pathways' if pw else 'species')+' (← decrease   0   increase →)')
 A.tick_params(axis='y',length=0,labelsize=7.2);A.set_xticks([-100,-50,0,50,100,150,200,250] if pw else [0,50,100,150,200]);A.tick_params(axis='x',labelsize=7);A.xaxis.label.set_size(7.7)
 if pw:
  A.legend(handles=[Patch(facecolor=c,label={'acnes':'C. acnes','Host-related':'Other host-related'}.get(g,g)) for g,c in pal.items()],loc='lower right',fontsize=6.45,ncol=2,columnspacing=.7,handlelength=1,handletextpad=.3,labelspacing=.12,borderpad=0)
 else:
  for k,t,h in [('Both',238,55),('Abundance only',295,13),('Prevalence only',310,13)]:
   F.add_artist(Rectangle((317/W,1-(t+h)/H),62/W,h/H,color='#F2F3F4',lw=0,transform=F.transFigure));txt(348,t+h/2,k+' ('+str((b.category==k).sum())+')',7.3,ha='center',va='center')
def ratios(A,b,pw):
 groups=list(pal) if pw else ['Oral','Environmental','Uncertain','Host-related','Gut','Urogenital']
 table=[]
 for i,g in enumerate(groups):
  sub=b[b.group==g];s=sub[(sub.pv_coef>0)&sub.category.isin(['Both','Prevalence only'])];left=0
  vals=[(s.category=='Prevalence only').sum(),((s.category=='Both')&(s.ab_effect>0)).sum(),((s.category=='Both')&(s.ab_effect<0)).sum()]
  table.append((g,len(sub),len(s),*vals))
  for j,nv in enumerate(vals):
   if nv:
    w=100*nv/len(sub);A.barh(i,w,left=left,color=[blue,green,red][j],height=.66);left+=w
  A.text(left+1,i,'%d/%d (%.1f%%)'%(len(s),len(sub),left) if len(sub) else 'Not represented',fontsize=7.1 if pw else 7.7,va='center')
 pd.DataFrame(table,columns=['group','denominator','rising','prevalence_only','both_increase','opposite']).to_csv(str(OUT/'fractions')+str(4 if pw else 2)+'.tsv',sep='\t',index=False)
 A.set(yticks=range(len(groups)),yticklabels=[{'acnes':r'$\it{C.\ acnes}$','Host-related':'Other host-related'}.get(g,g) if pw else g for g in groups],xlim=(0,128 if pw else 105),xticks=range(0,101,25),ylim=(len(groups)-.4,-.6),xlabel=('Pathways' if pw else 'Species')+' with increasing prevalence (%)')
 A.tick_params(labelsize=7.4);A.xaxis.label.set_size(8.1)
 A.legend(handles=[Patch(facecolor=c,label=l) for l,c in zip(['Prevalence only','Both increase','Prevalence ↑, abundance ↓'],[blue,green,red])],loc='upper right' if pw else 'lower center',bbox_to_anchor=(1,1.04) if pw else (.56,1.02),fontsize=6.8,ncol=1 if pw else 3,columnspacing=1,handlelength=1,labelspacing=.13,borderpad=.1)
if number == 2:
 start(2)
 a=pd.read_table(DATA/'Fig2/species_age.tsv',index_col=0)
 b=a.rename(columns={'taxon_group':'group','pv_coef_A':'pv_coef','ab_coef_A':'ab_effect'})
 tag(6,228,'C');tag(310,228,'D');tag(310,352,'E')
 scatter(ax(44,260,300,475),b,False);bars(ax(411,238,601,323),b,False);ratios(ax(354,375,603,475),b,False);save(2)

if number == 4:
 start(4)
 b=pd.read_table(DATA/'Fig4/pw_centered.tsv',index_col=0)
 curves(4,ax(344,44,459,193),ax(497,44,613,193));tag(392,224,'G');tag(392,350,'H');tag(6,224,'F')
 scatter(ax(42,257,312,482),b,True);bars(ax(440,239,763,322),b,True);ratios(ax(444,366,763,483),b,True);save(4)
