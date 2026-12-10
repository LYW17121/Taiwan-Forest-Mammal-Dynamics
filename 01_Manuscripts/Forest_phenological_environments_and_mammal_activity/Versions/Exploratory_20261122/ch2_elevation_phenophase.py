"""Within-site-year conditional Poisson month-adjusted phenological stage response by elevation.
Uses previously uploaded files and preexisting reproducible data preprocessing.
Rate contrasts descriptive; controls siteyear and Gregorian month, robust SE clustered by station.
"""
from ch2_pulse_robustness import conditional_fit
from ch2_resource_pulse_experiment import d
from scipy.stats import norm,chi2
import pandas as pd,numpy as np
out=[]
sp=['Sambar','Muntjac','Serow','WildBoar','Macaque']
for species in sp:
 for z in ['E1','E2','E3','E4','E5']:
  sub=d[(d.species==species)&(d.alt_zone==z)].copy()
  for m in range(2,13):sub[f'm{m}']=(sub.month==m).astype(float)
  month=[f'm{m}' for m in range(2,13)]
  for contrast in ['high_evi','high_irg','post_peak_1_2']:
   feats=month+[contrast]
   try:
    r=conditional_fit(sub,feats);b=float(r['beta'][-1]);se=float(r['se'][-1]);p=float(2*norm.sf(abs(b/se))) if se>0 else np.nan
    row={'species':species,'zone':z,'exposure':contrast,'RR':float(np.exp(b)),'CI_low':float(np.exp(b-1.96*se)),'CI_high':float(np.exp(b+1.96*se)),'p':p,'beta':b,'SE':se,'camera_sites':int(r['sites']),'informative_siteyears':int(r['groups']),'valid_months_in_model':int(r['n_month']),'events':float(r['events']),'converged':bool(r['success'])}
   except Exception as e:
    row={'species':species,'zone':z,'exposure':contrast,'error':str(e)}
   out.append(row)
   print(species,z,contrast,round(row.get('RR',np.nan),3),round(row.get('p',np.nan),4),row.get('converged'),flush=True)
R=pd.DataFrame(out);R.to_csv('/mnt/data/ch2_elevation_phenophase_effects.csv',index=False)
# Omnibus heterogeneity Q test (station clusters are disjoint across elevations)
H=[]
for (species,exposure),g in R.groupby(['species','exposure'],sort=False):
 s=g.loc[g.SE.notna() & g.SE.gt(0)& g.converged.eq(True) ].copy()
 if len(s)<2:continue
 w=1/(s.SE.to_numpy()**2);beta=s.beta.to_numpy();avg=np.sum(w*beta)/w.sum();q=np.sum(w*(beta-avg)**2);p=chi2.sf(q,len(s)-1)
 H.append({'species':species,'exposure':exposure,'Q':q,'df':len(s)-1,'p_heterogeneity':p,'zones_used':','.join(s.zone),'fixed_effect_pooled_RR':float(np.exp(avg))})
 pd.DataFrame(H).to_csv('/mnt/data/ch2_elevation_phenophase_heterogeneity.csv',index=False)
print('\n===== HIGH EVI =====\n',R.query("exposure=='high_evi'")[['species','zone','RR','CI_low','CI_high','p','camera_sites','informative_siteyears','events','converged']].round(3).to_string(index=False))
print('\n===== HIGH IRG =====\n',R.query("exposure=='high_irg'")[['species','zone','RR','CI_low','CI_high','p','camera_sites','informative_siteyears','events','converged']].round(3).to_string(index=False))
print('\n===== HETEROGENEITY =====\n',pd.DataFrame(H).round(5).to_string(index=False))
