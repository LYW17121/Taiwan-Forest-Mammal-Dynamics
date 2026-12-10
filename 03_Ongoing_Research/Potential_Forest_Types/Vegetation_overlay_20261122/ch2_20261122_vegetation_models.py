"""First actual mapped forest type x mammal monthly phenology models.
Project scope: 2015-2024 Taiwanese camera traps and vegetation series, mapped 2012 historical vegetation.
Ecological classification pre-selected from documented map FORMATION; data-driven p-value optimization prohibited.
Output contains no geographic coordinates except separate station-class table from overlay script.
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.optimize import minimize
from scipy.stats import norm,chi2
from numpy.linalg import pinv
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT=Path('/mnt/data/ch2_realveg_results');FILES=Path('/mnt/data/files')
station=pd.read_csv(OUT/'station_vegetation_final_classified.csv')
a=pd.read_csv(FILES/'animal_RAI_2015_2024_monthly_long_v3.csv',usecols=['species','CID','year','month','D','H','valid_obs_species','alt_zone'],low_memory=False)
v=pd.read_csv(FILES/'CTS_IRG_monthly_EVI_based_fitOK.csv',usecols=['station_id','year','month','IRG_mean_month','EVI_mean_month'],low_memory=False)
annual=pd.read_csv(FILES/'CTS_resource_annual_metrics_EVI_based_fitOK.csv',usecols=['station_id','year','IRG_concentration','EVI_mean','EVI_amp'],low_memory=False)
map_group={'Broadleaf forest':'Broadleaf','Plantation':'Plantation','Conifer forest':'Conifer/mixed','Mixed conifer–broadleaf':'Conifer/mixed'}
station['forest500']=station.habitat_primary.map(map_group)
station['forest_point']=station.point_habitat.map(map_group)
assert not station.CID.duplicated().any()
for name in ['forest500','forest_point']:
 print('\nFOREST DISTRIBUTION',name,'\n',station[name].value_counts(dropna=False).to_string(),flush=True)
# EVI/IRG seasonal raw data descriptive: each camera site equal weight
veg_mon=v.merge(station[['CID','forest500','forest_point','dominant_FORMATION','mapped_fraction_500m']],left_on='station_id',right_on='CID',how='inner')
monthly=[]
for typ in ['forest500','forest_point']:
 g=veg_mon.dropna(subset=[typ]).copy()
 avg=g.groupby([typ,'station_id','month'],as_index=False).agg(EVI=('EVI_mean_month','mean'),IRG=('IRG_mean_month','mean'),n_years=('year','nunique'))
 res=avg.groupby([typ,'month'],as_index=False).agg(EVI_mean=('EVI','mean'),EVI_sd=('EVI','std'),IRG_mean=('IRG','mean'),IRG_sd=('IRG','std'),n_stations=('station_id','nunique'))
 res=res.rename(columns={typ:'forest_type'});res['method']=typ;monthly.append(res)
monthly=pd.concat(monthly,ignore_index=True)
monthly.to_csv(OUT/'actual_vegetation_resource_monthly.csv',index=False)
site_metric=annual.groupby('station_id',as_index=False).agg(EVI_mean=('EVI_mean','median'),EVI_amp=('EVI_amp','median'),IRG_concentration=('IRG_concentration','median'),n_years=('year','nunique'))
site_metric=site_metric.merge(station[['CID','forest500','forest_point','dominant_FORMATION','alt_m']],left_on='station_id',right_on='CID',how='left')
site_metric.to_csv(OUT/'actual_vegetation_site_phenology_summary.csv',index=False)
summary=site_metric.groupby('forest500',dropna=False).agg(n_stations=('station_id','nunique'),median_EVI=('EVI_mean','median'),median_EVI_amp=('EVI_amp','median'),median_IRG_concentration=('IRG_concentration','median'),median_alt_m=('alt_m','median')).reset_index()
summary.to_csv(OUT/'actual_vegetation_forest_phenology_summary.csv',index=False)
print('\nPHENOLOGY BY 500m FOREST\n',summary.to_string(index=False),flush=True)
# Phase labels identical to previous model
for raw,label in [('EVI_mean_month','high_evi'),('IRG_mean_month','high_irg')]:
 v[label]=(v.groupby(['station_id','year'])[raw].rank(method='first',pct=True)>=10/12).astype(int)
peak=v.loc[v.groupby(['station_id','year']).IRG_mean_month.idxmax(),['station_id','year','month']].rename(columns={'month':'peak_month'})
v=v.merge(peak,on=['station_id','year'],validate='many_to_one')
v['post_peak_1_2']=(((v.month-v.peak_month+12)%12).isin([1,2])).astype(int)
sp=['Sambar','Muntjac','Serow','WildBoar','Macaque']
a=a.loc[a.species.isin(sp)&a.valid_obs_species.eq(True)&a.H.gt(0)&a.D.notna()]
d=a.merge(v[['station_id','year','month','EVI_mean_month','IRG_mean_month','high_evi','high_irg','post_peak_1_2']],left_on=['CID','year','month'],right_on=['station_id','year','month'],validate='many_to_one')
d=d.merge(station[['CID','forest500','forest_point']],on='CID',how='left',validate='many_to_one')
d['siteyear']=d.CID.astype(str)+'__'+d.year.astype(str)
for m in range(2,13):d[f'm{m}']=(d.month==m).astype(float)
act=[]
for typ in ['forest500','forest_point']:
 tmp=d.dropna(subset=[typ]).groupby([typ,'species','month'],as_index=False).agg(events=('D','sum'),hours=('H','sum'),sites=('CID','nunique'))
 tmp=tmp.rename(columns={typ:'forest_type'});tmp['method']=typ
 tmp['detection_events_per_100_camera_days']=2400*tmp.events/tmp.hours
 act.append(tmp)
pd.concat(act,ignore_index=True).to_csv(OUT/'actual_vegetation_mammal_monthly.csv',index=False)
# Conditional poisson stratum siteyear, month adjustment, station-clustered robust sandwich

def fit_conditional(g,feature):
 cols=[f'm{i}' for i in range(2,13)]+[feature]
 g=g.reset_index(drop=True)
 group,_=pd.factorize(g.siteyear);total=np.bincount(group,weights=g.D)
 g=g.loc[total[group]>0].reset_index(drop=True)
 if len(g)<150 or g.CID.nunique()<8 or g.D.sum()<60:return None
 ids,_=pd.factorize(g.siteyear);stids,_=pd.factorize(g.CID)
 n=ids.max()+1;ns=stids.max()+1
 X=g[cols].to_numpy(float);Y=g.D.to_numpy(float);logH=np.log(g.H.to_numpy(float))
 T=np.bincount(ids,weights=Y,minlength=n)
 def loss_grad(beta):
  z=X@beta+logH
  mx=np.full(n,-np.inf);np.maximum.at(mx,ids,z)
  ex=np.exp(z-mx[ids]);den=np.bincount(ids,weights=ex,minlength=n)
  w=ex/den[ids]
  val=-Y@z+T@(mx+np.log(den))
  return val,-X.T@(Y-T[ids]*w),w
 def fg(b):
  val,gr,_=loss_grad(b);return val,gr
 opt=minimize(fg,np.zeros(X.shape[1]),jac=True,method='L-BFGS-B',options={'maxiter':220,'ftol':1e-11})
 _,_,w=loss_grad(opt.x);vrow=T[ids]*w
 H=X.T@(vrow[:,None]*X)
 gx=np.zeros((n,X.shape[1]));np.add.at(gx,ids,w[:,None]*X)
 H-= (gx*T[:,None]).T@gx
 u=np.zeros((ns,X.shape[1]));np.add.at(u,stids,(Y-vrow)[:,None]*X)
 inv=pinv(H,rcond=1e-10)
 V=inv@(u.T@u)@inv*(ns/(ns-1))
 b=opt.x[-1];se=np.sqrt(max(0,V[-1,-1]));p=float(2*norm.sf(abs(b/se))) if se>0 else np.nan
 return dict(RR=float(np.exp(b)),CI_low=float(np.exp(b-1.96*se)),CI_high=float(np.exp(b+1.96*se)),p=p,beta=float(b),SE=float(se),camera_sites=int(ns),siteyears=int(n),valid_months=int(len(g)),events=float(Y.sum()),converged=bool(opt.success))

rows=[]
for typ in ['forest500','forest_point']:
 for species in sp:
  for forest in ['Broadleaf','Plantation','Conifer/mixed']:
   g=d[(d.species==species)&(d[typ]==forest)]
   for expo in ['high_evi','high_irg','post_peak_1_2']:
    try:r=fit_conditional(g,expo)
    except Exception as e:r={'error':repr(e)}
    rows.append(dict(classification=typ,species=species,forest_type=forest,exposure=expo,**(r or {})))
    print(typ,species,forest,expo,'RR',round(r['RR'],3) if r and 'RR' in r else None,'p',round(r['p'],4) if r and 'p' in r else None,flush=True)
R=pd.DataFrame(rows);R.to_csv(OUT/'actual_vegetation_species_model_effects.csv',index=False)
# Heterogeneity tests across mapped forest groups, estimated on DISJOINT station sets
het=[]
for (typ,species,expo),g in R.groupby(['classification','species','exposure']):
 s=g[(g.SE>0)&g.converged.eq(True)].copy()
 if len(s)<2:continue
 w=1/s.SE**2;b=s.beta;mu=(w*b).sum()/w.sum();Q=float((w*(b-mu)**2).sum())
 het.append(dict(classification=typ,species=species,exposure=expo,groups=int(len(s)),Q=Q,df=int(len(s)-1),p_heterogeneity=float(chi2.sf(Q,len(s)-1)),RR_pooled=float(np.exp(mu))))
H=pd.DataFrame(het).sort_values(['classification','species','exposure'])
H.to_csv(OUT/'actual_vegetation_heterogeneity.csv',index=False)
print('\nMAIN EFFECTS strict 500m high EVI\n',R.query("classification=='forest500' and exposure=='high_evi'")[['species','forest_type','RR','CI_low','CI_high','p','camera_sites','events']].round(4).to_string(index=False),flush=True)
print('\nHETEROGENEITY strict 500m\n',H.query("classification=='forest500'").round(5).to_string(index=False),flush=True)
# Diagram and figures: NO camera coordinates shown
plt.rcParams.update({'font.size':10})
fig,axes=plt.subplots(1,2,figsize=(12,4.1),constrained_layout=True)
for ix,metric in enumerate(['EVI_mean','IRG_mean']):
 for typ in ['Broadleaf','Plantation','Conifer/mixed']:
  q=monthly[(monthly.method=='forest500')&(monthly.forest_type==typ)]
  axes[ix].plot(q.month,q[metric],marker='o',label=typ)
 axes[ix].set(title=('Canopy EVI' if ix==0 else 'Vegetation green-up rate (IRG)'),xlabel='Month',xticks=range(1,13),ylabel=('EVI' if ix==0 else 'Scaled IRG'))
 axes[ix].grid(alpha=.2);axes[ix].legend(fontsize=8)
fig.suptitle('Actual mapped forest types: 500-m dominant classes (coverage ≥50%, mapped majority ≥50%)')
fig.savefig(OUT/'figure_actual_vegetation_EVI_IRG_seasonality.png',dpi=170,bbox_inches='tight');plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(12,6),constrained_layout=True)
for ix,exposure in enumerate(['high_evi','high_irg']):
 for j,forest in enumerate(['Broadleaf','Plantation','Conifer/mixed']):
  x=R[(R.classification=='forest500')&(R.forest_type==forest)&(R.exposure==exposure)].set_index('species')
  for k,spc in enumerate(sp):
   if spc not in x.index:continue
   row=x.loc[spc];y=k+(j-1)*.22
   if pd.isna(row.RR):continue
   axs[ix].errorbar(row.RR,y,xerr=[[row.RR-row.CI_low],[row.CI_high-row.RR]],fmt='o',capsize=2,label=forest if k==0 else None)
 axs[ix].axvline(1,color='gray',ls='--');axs[ix].set_xscale('log')
 axs[ix].set(yticks=range(5),yticklabels=sp, xlabel='Rate ratio (log scale; 95% CI)',title=('High EVI' if ix==0 else 'High IRG'))
 axs[ix].grid(axis='x',alpha=.15);axs[ix].legend(loc='lower right',fontsize=8)
fig.suptitle('Mapped vegetation × phenological stage × five mammal species (exploratory)')
fig.savefig(OUT/'figure_actual_vegetation_mammal_phenophase_RR.png',dpi=170,bbox_inches='tight');plt.close(fig)
print('\nFiles saved',flush=True)
