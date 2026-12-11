from pathlib import Path
import pandas as pd,numpy as np,json
from scipy.stats import false_discovery_control
import os
P=Path(__file__).resolve().parents[2]/'results/Fig5/refit'
r=pd.read_csv(P/'mediation_unscreened.tsv',sep='\t');keys=['scenario','phenotype','taxon','direction']
t=r[keys+['n','a','a_p']].copy();t.direction=t.direction.map({'skin_to_taxon':'taxon_to_skin','taxon_to_skin':'skin_to_taxon'});t=t.rename(columns={'n':'total_n','a':'total_std','a_p':'total_p'});r=r.merge(t,on=keys,validate='one_to_one');assert (r.n==r.total_n).all()
r['passes_age_gates']=(r.total_p<=.05)&(r.a_p<=.05);r['supported']=(r.q_global_BH<=.05)&r.passes_age_gates
for scenario,g in r.groupby('scenario'):
 assert len(g)==4160
 assert np.allclose(false_discovery_control(g.p_joint.to_numpy(),method='bh'),g.q_global_BH)
r.to_csv(P/'screened_all_models.tsv',sep='\t',index=False)
records=[];display=[]
for (ph,taxon),g in r.query('scenario=="all"').groupby(['phenotype','taxon']):
 e=g[g.direction=='skin_to_taxon'].iloc[0];m=g[g.direction=='taxon_to_skin'].iloc[0]
 if not(e.supported or m.supported):continue
 both=bool(e.supported and m.supported);panel=('B' if abs(e.indirect)>=abs(m.indirect) else 'C') if both else ('B' if e.supported else 'C')
 category='Direction unresolved' if both else ('Phenotype-mediated only' if e.supported else 'Taxon-mediated only')
 rec={'phenotype':ph,'taxon':taxon,'panel':panel,'underline':not both,'category':category,'skin_supported':bool(e.supported),'taxon_supported':bool(m.supported),'indirect_skin':float(e.indirect),'indirect_taxon':float(m.indirect)}
 records.append(rec);row=(e if panel=='B' else m).to_dict();row.update({k:rec[k] for k in ['panel','underline','category']});display.append(row)
pairs=pd.DataFrame(records);disp=pd.DataFrame(display);assert disp.supported.all();assert not disp.duplicated(['phenotype','taxon']).any()
pairs.to_csv(P/'pair_assignments.tsv',sep='\t',index=False);disp.to_csv(P/'display_models.tsv',sep='\t',index=False)
r.groupby(['scenario','phenotype','direction']).agg(tested=('p_joint','size'),n=('n','min'),supported=('supported','sum'),age_gate_pass=('passes_age_gates','sum')).reset_index().to_csv(P/'support_by_phenotype.tsv',sep='\t',index=False)
old=pd.read_csv(Path(os.environ['MAM_INPUT_DIR'])/'previous_screened_all_models.tsv',sep='\t');matched=r.merge(old,on=keys,suffixes=('_new','_old'),validate='one_to_one');delta={c:float(np.nanmax(np.abs(matched[c+'_new']-matched[c+'_old']))) for c in ['a','b','indirect','a_p','b_p','p_joint']}
assert max(delta.values())<1e-7,delta
r.query('phenotype in ["ph_face","hydration_face"]').to_csv(P/'pH_hydration_all_results.tsv',sep='\t',index=False)
summary={'tests_per_scenario':4160,'taxa':int(r.taxon.nunique()),'phenotypes':int(r.phenotype.nunique()),'pairs':len(pairs),'B_pairs':int((disp.panel=='B').sum()),'C_pairs':int((disp.panel=='C').sum()),'both_supported':int((pairs.category=='Direction unresolved').sum()),'phenotype_only':int((pairs.category=='Phenotype-mediated only').sum()),'taxon_only':int((pairs.category=='Taxon-mediated only').sum()),'pH_display_pairs':int((pairs.phenotype=='ph_face').sum()),'hydration_display_pairs':int((pairs.phenotype=='hydration_face').sum()),'previous_coefficients_validation_max_abs_difference':delta}
(P/'analysis_summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
