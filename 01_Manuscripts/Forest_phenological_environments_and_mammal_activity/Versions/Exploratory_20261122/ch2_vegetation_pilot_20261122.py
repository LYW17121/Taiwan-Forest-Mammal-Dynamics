"""Pilot Chapter 2: unsupervised PHENOLOGICAL regimes (NOT mapped vegetation communities)
Uses uploaded local camera and MODIS CSVs only. No outgoing location requests.
Within-station-year conditional Poisson, calendar month controls, camera-clustered sandwich SE.
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.optimize import minimize
from scipy.stats import norm
from numpy.linalg import pinv
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import geopandas as gpd

ROOT=Path('/mnt/data'); FILES=ROOT/'files'
a=pd.read_csv(FILES/'animal_RAI_2015_2024_monthly_long_v3.csv',usecols=['species','CID','year','month','D','H','valid_obs_species','alt_zone'],low_memory=False)
v=pd.read_csv(FILES/'CTS_IRG_monthly_EVI_based_fitOK.csv')
yr=pd.read_csv(FILES/'CTS_resource_annual_metrics_EVI_based_fitOK.csv')
sites=pd.read_csv(ROOT/'ch2_station_vegetation_join_ready_20261122.csv')

# A multiyear site-level phenotype, defined without any animal observations.
metrics=['EVI_mean','EVI_amp','IRG_concentration']
yr=yr.loc[yr.year.between(2016,2024)].copy()
sy=yr.groupby('station_id').agg(**{c:(c,'median') for c in metrics},n_years=('year','nunique')).reset_index()
sy=sy.loc[sy.n_years.ge(4)].copy()
# limit influence of extreme fitted values; not statistical testing or optimizing k
Z=sy[metrics].copy()
for c in metrics:
    Z[c]=Z[c].clip(Z[c].quantile(.01),Z[c].quantile(.99))
Z=StandardScaler().fit_transform(Z)
cl=KMeans(n_clusters=3,n_init=30,random_state=20261122).fit_predict(Z)
sy['raw_cluster']=cl
order=sy.groupby('raw_cluster').EVI_mean.median().sort_values().index.tolist()
remap={old:'P'+str(i+1) for i,old in enumerate(order)}
sy['phenoregime']=sy.raw_cluster.map(remap)
sy[['station_id','phenoregime','n_years']+metrics].to_csv(ROOT/'ch2_site_phenology_regimes.csv',index=False)

# Export GIS-ready stations, without sending coordinates to third parties
ss=sites.merge(sy[['station_id','phenoregime']+metrics],left_on='CID',right_on='station_id',how='left')
ss['community_verification']='UNASSIGNED; phenoregime is NOT vegetation type'
ss.to_csv(ROOT/'ch2_vegetation_station_gis_ready.csv',index=False)
p=ss.dropna(subset=['X_TWD97_TM2_EPSG3826','Y_TWD97_TM2_EPSG3826']).copy()
gdf=gpd.GeoDataFrame(p,geometry=gpd.points_from_xy(p.X_TWD97_TM2_EPSG3826,p.Y_TWD97_TM2_EPSG3826),crs='EPSG:3826')
gdf.to_file(ROOT/'ch2_camera_sites_epsg3826.gpkg',layer='camera_stations',driver='GPKG')

# Resource seasonality: each station equally weighted
w=v.merge(sy[['station_id','phenoregime']],on='station_id',how='inner')
stat_m=w.groupby(['phenoregime','station_id','month'],as_index=False).agg(EVI=('EVI_mean_month','mean'),IRG=('IRG_mean_month','mean'))
res_m=stat_m.groupby(['phenoregime','month'],as_index=False).agg(EVI_mean=('EVI','mean'),IRG_mean=('IRG','mean'),station_count=('station_id','nunique'))
res_m.to_csv(ROOT/'ch2_phenoregime_resource_monthly.csv',index=False)

# Animal observations + within site-year EVI and IRG high phases
w2=v.merge(sy[['station_id','phenoregime']],on='station_id',how='inner').copy()
for raw,label in [('EVI_mean_month','high_evi'),('IRG_mean_month','high_irg')]:
    w2[label]=(w2.groupby(['station_id','year'])[raw].rank(method='first',pct=True)>=10/12).astype(float)
    # label is pre-defined upper quartile of 12 monthly values
ani=a.loc[a.species.isin(['Sambar','Muntjac','Serow','WildBoar','Macaque']) & a.valid_obs_species.eq(True) & a.H.gt(0)&a.D.notna()].copy()
d=ani.merge(w2[['station_id','year','month','phenoregime','EVI_mean_month','IRG_mean_month','high_evi','high_irg']],left_on=['CID','year','month'],right_on=['station_id','year','month'],how='inner',validate='many_to_one')
d['siteyear']=d.CID.astype(str)+'__'+d.year.astype(str)
for m in range(2,13):d[f'm{m}']=(d.month==m).astype(float)

# Matched camera-month effort-weighted observed rate for display
activity=d.groupby(['phenoregime','species','month'],as_index=False).agg(events=('D','sum'),hours=('H','sum'),site_years=('siteyear','nunique'))
activity['events_per_100_camera_days']=activity.events/activity.hours*2400
activity.to_csv(ROOT/'ch2_phenoregime_animal_monthly.csv',index=False)

# conditional poisson, matching earlier comparison but without importing scripts with top-level code
def fit_conditional(g,feature):
    cols=['m'+str(m) for m in range(2,13)]+[feature]
    g=g.copy().reset_index(drop=True)
    group,_=pd.factorize(g.siteyear);t=np.bincount(group,weights=g.D)
    g=g.loc[t[group]>0].reset_index(drop=True)
    if len(g)<200 or g.CID.nunique()<10: return None
    ids,_=pd.factorize(g.siteyear);stids,_=pd.factorize(g.CID)
    n=ids.max()+1;ns=stids.max()+1
    X=g[cols].to_numpy(float);Y=g.D.to_numpy(float);logE=np.log(g.H.to_numpy(float))
    T=np.bincount(ids,weights=Y,minlength=n)
    def loss_grad(beta):
        z=X@beta+logE
        mx=np.full(n,-np.inf);np.maximum.at(mx,ids,z)
        ex=np.exp(z-mx[ids]);den=np.bincount(ids,weights=ex,minlength=n)
        w=ex/den[ids]
        val=-Y@z+T@(mx+np.log(den))
        return val,-X.T@(Y-T[ids]*w),w
    def fn(b):
        val,gr,_=loss_grad(b);return val,gr
    opt=minimize(fn,np.zeros(X.shape[1]),jac=True,method='L-BFGS-B',options={'maxiter':180,'ftol':1e-11})
    _,_,wgt=loss_grad(opt.x)
    vrow=T[ids]*wgt
    h=X.T@(vrow[:,None]*X)
    gx=np.zeros((n,X.shape[1]));np.add.at(gx,ids,wgt[:,None]*X)
    h -= (gx*T[:,None]).T@gx
    u=np.zeros((ns,X.shape[1]));np.add.at(u,stids,(Y-vrow)[:,None]*X)
    inv=pinv(h,rcond=1e-10)
    V=inv@(u.T@u)@inv*(ns/(ns-1))
    b=opt.x[-1];se=np.sqrt(max(0,V[-1,-1]));pval=float(2*norm.sf(abs(b/se))) if se>0 else np.nan
    return {'RR':np.exp(b),'low':np.exp(b-1.96*se),'high':np.exp(b+1.96*se),'p':pval,'beta':b,'SE':se,'sites':ns,'informative_siteyears':n,'months':len(g),'events':Y.sum(),'converged':opt.success}

rows=[]
for sp in ['Sambar','Muntjac','Serow','WildBoar','Macaque']:
    for regime in ['P1','P2','P3']:
        gg=d.loc[d.species.eq(sp)&d.phenoregime.eq(regime)].copy()
        for feature in ['high_evi','high_irg']:
            r=fit_conditional(gg,feature)
            rows.append({'species':sp,'phenoregime':regime,'exposure':feature,**(r or {})})
            print(sp,regime,feature,'RR',None if r is None else round(r['RR'],3),'p',None if r is None else round(r['p'],4),flush=True)
result=pd.DataFrame(rows)
result.to_csv(ROOT/'ch2_phenoregime_animal_effects.csv',index=False)

# Site-level summary
stats=ss.groupby('phenoregime',dropna=False).agg(stations=('CID','size'),with_coordinates=('X_TWD97_TM2_EPSG3826','count'),median_altitude=('alt_m','median'),EVI_mean=('EVI_mean','median'),EVI_amp=('EVI_amp','median'),IRG_concentration=('IRG_concentration','median')).reset_index()
stats.to_csv(ROOT/'ch2_phenoregime_site_summary.csv',index=False)

# Visuals: plots use matplotlib default colors
fig,axs=plt.subplots(1,2,figsize=(11,4),constrained_layout=True)
for phase in ['P1','P2','P3']:
    g=res_m[res_m.phenoregime==phase]
    axs[0].plot(g.month,g.EVI_mean,marker='o',label=phase)
    axs[1].plot(g.month,g.IRG_mean,marker='o',label=phase)
for ax,tit,yl in zip(axs,['EVI seasonal trajectory','IRG seasonal trajectory'],['EVI (fitted)','IRG (scaled)']):
    ax.set(title=tit,xlabel='Month',ylabel=yl,xticks=list(range(1,13)))
    ax.grid(alpha=.2);ax.legend(title='Phenology regime')
fig.suptitle('Vegetation phenology regimes (not verified forest communities)')
fig.savefig(ROOT/'ch2_phenoregime_resource_curves.png',dpi=190,bbox_inches='tight');plt.close(fig)

fig,axs=plt.subplots(1,2,figsize=(11,4),sharex=True,constrained_layout=True)
for j,expo in enumerate(['high_evi','high_irg']):
    ax=axs[j]
    for ix,sp in enumerate(['Sambar','Muntjac','Serow']):
        gg=result[(result.species==sp)&(result.exposure==expo)].set_index('phenoregime')
        for zidx,z in enumerate(['P1','P2','P3']):
            if z not in gg.index:continue
            r=gg.loc[z];y=ix+(.24*(zidx-1))
            if not np.isfinite(r.RR):continue
            ax.errorbar(r.RR,y,xerr=[[r.RR-r.low],[r.high-r.RR]],fmt='o',capsize=2,color=f'C{zidx}')
    ax.axvline(1,ls='--',color='gray',lw=1)
    ax.set(xlabel='Camera detection-rate ratio (95% CI)',yticks=[0,1,2],yticklabels=['Sambar','Muntjac','Serow'],title='Top-3 '+('EVI' if expo=='high_evi' else 'IRG')+' months')
    ax.grid(axis='x',alpha=.15)
ax.legend(handles=[Line2D([0],[0],marker='o',color=f'C{i}',lw=0,label='P'+str(i+1)) for i in range(3)],title='Phenology regime',loc='lower right')
fig.suptitle('Exploratory conditional Poisson associations by spectral phenology regime')
fig.savefig(ROOT/'ch2_phenoregime_animal_effects.png',dpi=190,bbox_inches='tight');plt.close(fig)

print('\nSITE SUMMARY\n',stats.to_string(index=False))
print('\nMAIN EFFECTS\n',result.query("species in ['Sambar','Muntjac','Serow']")[['species','phenoregime','exposure','RR','low','high','p','sites','converged']].round(3).to_string(index=False))
