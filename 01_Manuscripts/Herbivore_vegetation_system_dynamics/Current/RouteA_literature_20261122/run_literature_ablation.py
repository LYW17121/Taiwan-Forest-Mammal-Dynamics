from pathlib import Path
import sys
sys.path.insert(0,'/mnt/data')
import routeA_full25_literature_model as m
import pandas as pd
oldB=[.038,.064,.048];oldD=[.010,.014,.012]
newB=m.B_REF.tolist();newD=m.D_REF.tolist()
oldM=[150.,10.,35.];newM=[150.,10.,30.]
rows=[]
for name,b,d,mass in [
 ('old_demography_old_mass',oldB,oldD,oldM),
 ('old_demography_updated_mass',oldB,oldD,newM),
 ('updated_demography_old_mass',newB,newD,oldM),
 ('updated_demography_updated_mass',newB,newD,newM),
]:
 change={}
 for k,sp in enumerate(m.SPEC):
  change['b_'+sp]=b[k];change['d_'+sp]=d[k];change['mass_'+sp]=mass[k]
 r,_=m.simulate(overrides=change)
 for j,z in enumerate(m.ZONES):
  rows.append({'scenario':name,'zone':z,'Ntail':float(r['Ntail'][0,j]),'Rtail':float(r['Rtail'][0,j]),'N_final':float(r['Ntotal_final'][0,j]),'R_final':float(r['Rtotal_final'][0,j])})
df=pd.DataFrame(rows)
out=Path('/mnt/data/RouteA_Literature_Updated_20261122/07_ablation_demography_vs_bodymass.csv');df.to_csv(out,index=False)
print(df.pivot(index='zone',columns='scenario',values='Rtail').round(4))
print(df.pivot(index='zone',columns='scenario',values='Ntail').round(4))
