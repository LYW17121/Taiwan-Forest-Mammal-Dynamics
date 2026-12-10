"""Within-camera-year resource pulse contrast and out-of-sample calendar vs phenology models.
Exploratory analog to used/available design, not GPS resource selection.
"""
import pandas as pd, numpy as np
from scipy.optimize import brentq, minimize
from scipy.special import logsumexp
from scipy.stats import norm
from pathlib import Path
ROOT=Path('/mnt/data/files'); OUT=Path('/mnt/data')
a=pd.read_csv(ROOT/'animal_RAI_2015_2024_monthly_long_v3.csv',usecols=['species','CID','year','month','D','H','valid_obs_species','alt_zone'],low_memory=False)
v=pd.read_csv(ROOT/'CTS_IRG_monthly_EVI_based_fitOK.csv',usecols=['station_id','year','month','IRG_mean_month','EVI_mean_month'],low_memory=False)
v=v.sort_values(['station_id','year','month'])
v['irg_rank']=v.groupby(['station_id','year']).IRG_mean_month.rank(method='first',pct=True)
v['evi_rank']=v.groupby(['station_id','year']).EVI_mean_month.rank(method='first',pct=True)
v['high_irg']=(v.irg_rank>=10/12).astype(int)
v['high_evi']=(v.evi_rank>=10/12).astype(int)
v['low_evi']=(v.evi_rank<=3/12).astype(int)
# first month following the highest IRG (circular within year)
v['irg_peak_month']=v.loc[v.groupby(['station_id','year']).IRG_mean_month.idxmax()].set_index(['station_id','year']).IRG_mean_month.reindex(pd.MultiIndex.from_frame(v[['station_id','year']])).to_numpy() if False else v.groupby(['station_id','year']).month.transform(lambda x: x.iloc[0])
peak=v.loc[v.groupby(['station_id','year']).IRG_mean_month.idxmax(),['station_id','year','month']].rename(columns={'month':'peak_month'})
v=v.drop(columns='irg_peak_month').merge(peak,on=['station_id','year'],validate='many_to_one')
v['post_peak_1_2']=(((v.month-v.peak_month+12)%12).isin([1,2])).astype(int)
v['near_peak_0_2']=(((v.month-v.peak_month+12)%12).isin([0,1,2])).astype(int)
v['pre_peak_1_2']=(((v.peak_month-v.month+12)%12).isin([1,2])).astype(int)
d=a.loc[a.valid_obs_species.eq(True) & a.H.gt(0)].merge(v,left_on=['CID','year','month'],right_on=['station_id','year','month'],validate='many_to_one')
d=d.loc[d.D.notna() & d.H.notna()].copy(); d['siteyear']=d.CID.astype(str)+'__'+d.year.astype(str)

def binary_fit(data,feature,scope='all'):
    dd=data.copy()
    b=dd.groupby(['CID','year',feature],sort=False).agg(Y=('D','sum'),H=('H','sum')).reset_index()
    piv=b.pivot(index=['CID','year'],columns=feature,values=['Y','H']).fillna(0)
    if (('H',0) not in piv.columns) or (('H',1) not in piv.columns):return None
    E0=piv[('H',0)].to_numpy(); E1=piv[('H',1)].to_numpy(); Y0=piv[('Y',0)].to_numpy();Y1=piv[('Y',1)].to_numpy()
    mask=(E0>0)&(E1>0)&((Y0+Y1)>0)
    E0,E1,Y0,Y1=E0[mask],E1[mask],Y0[mask],Y1[mask]
    groups=piv.index[mask];N=Y0+Y1
    def score(x):
      q=np.exp(np.clip(x,-40,40))*E1/(E0+np.exp(np.clip(x,-40,40))*E1)
      return (Y1-N*q).sum()
    try: bhat=brentq(score,-20,20)
    except: return None
    q=np.exp(bhat)*E1/(E0+np.exp(bhat)*E1)
    fisher=(N*q*(1-q)).sum()
    uu=pd.DataFrame({'site':groups.get_level_values(0),'u':Y1-N*q}).groupby('site').u.sum()
    SE=(np.sum(uu**2)**.5)/fisher
    pval=2*norm.sf(abs(bhat/SE))
    return dict(scope=scope,contrast=feature,RR=np.exp(bhat),CI_lo=np.exp(bhat-1.96*SE),CI_hi=np.exp(bhat+1.96*SE),p=pval, n_informative_siteyear=int(mask.sum()), n_sites=len(uu),events=float(N.sum()),b=bhat,se=SE)

def conditional_fit_eval(tr,te,cols):
    # input feature array columns, within-site-year multinomial likelihood, offsets H
    tr=tr.reset_index(drop=True).copy();te=te.reset_index(drop=True).copy()
    def prepare(dd):
      codes,labels=pd.factorize(dd.siteyear)
      count=np.bincount(codes,weights=dd.D)
      keep=(count[codes]>0)
      dd=dd.loc[keep].reset_index(drop=True)
      codes,labels=pd.factorize(dd.siteyear)
      return dd,codes
    tr,ct=prepare(tr);te,cv=prepare(te)
    X=tr[cols].to_numpy(float); Y=tr.D.to_numpy(float); E=tr.H.to_numpy(float);T=np.bincount(ct,weights=Y)
    N=len(T);K=len(cols)
    def likelihood(beta,ret_grad=True):
        z=X@beta+np.log(E)
        # stable group softmax
        mx=np.full(N,-np.inf);np.maximum.at(mx,ct,z)
        ex=np.exp(z-mx[ct]);den=np.bincount(ct,weights=ex,minlength=N)
        w=ex/den[ct]
        val= - np.dot(Y,z)+np.dot(T, mx+np.log(den))
        grad= -(Y-T[ct]*w)@X
        return val,grad
    if K:
      opt=minimize(likelihood,np.zeros(K),jac=True,method='L-BFGS-B',options={'maxiter':250,'ftol':1e-11})
      beta=opt.x
    else:beta=np.zeros(0)
    def score(df):
      groups,_=pd.factorize(df.siteyear)
      Z=df[cols].to_numpy(float)@beta+np.log(df.H.to_numpy(float))
      Y=df.D.to_numpy(float)
      M=groups.max()+1
      mx=np.full(M,-np.inf);np.maximum.at(mx,groups,Z)
      ex=np.exp(Z-mx[groups]);den=np.bincount(groups,weights=ex,minlength=M)
      counts=np.bincount(groups,weights=Y,minlength=M)
      logp=Z-mx[groups]-np.log(den[groups]);
      return np.dot(Y,logp),Y.sum(),len(counts)
    train_ll,train_events,train_grps=score(tr)
    test_ll,test_events,test_grps=score(te)
    return {'coefs':beta.tolist(),'train_score_per_event':train_ll/train_events,'test_score_per_event':test_ll/test_events,'n_train_events':train_events,'n_test_events':test_events,'n_train_groups':train_grps,'n_test_groups':test_grps}

if __name__=='__main__':
  contrasts=[]; models=[]
  for sp in ['Sambar','Muntjac','Serow','WildBoar','Macaque']:
    for scope in ['all']+(['E4_E5'] if sp=='Sambar' else []):
      g=d[d.species.eq(sp) & (d.alt_zone.isin(['E4','E5']) if scope=='E4_E5' else True)].copy()
      for feat in ['high_irg','post_peak_1_2','near_peak_0_2','high_evi','low_evi']:
        one=binary_fit(g,feat,scope)
        if one:contrasts.append(dict(species=sp,**one))
    g=d[d.species.eq(sp)].copy()
    for m in range(2,13):g[f'month_{m}']=(g.month==m).astype(float)
    # Shifted IRG rank (linear within seasonal year) & high-IRG flag
    g['irg_rank_centered']=(g.irg_rank-.5)*2
    g['evi_rank_centered']=(g.evi_rank-.5)*2
    g['irg_rank_sq']=g.irg_rank_centered**2
    configs={
      'effort_only':[],
      'calendar':[f'month_{m}' for m in range(2,13)],
      'IRG_stage':['irg_rank_centered','irg_rank_sq'],
      'EVI_stage':['evi_rank_centered'],
      'calendar+IRG':[f'month_{m}' for m in range(2,13)]+['irg_rank_centered','irg_rank_sq'],
      'calendar+EVI':[f'month_{m}' for m in range(2,13)]+['evi_rank_centered'],
      'calendar+both':[f'month_{m}' for m in range(2,13)]+['irg_rank_centered','irg_rank_sq','evi_rank_centered']
    }
    # Time blocked holdout 2022–2024, train 2015–21
    tr=g[g.year<=2021];te=g[g.year>=2022]
    for name,cols in configs.items():
       res=conditional_fit_eval(tr,te,cols)
       models.append(dict(species=sp,model=name,**res))
       print('CV',sp,name,round(res['test_score_per_event'],5),'N test',res['n_test_events'],flush=True)
  C=pd.DataFrame(contrasts);C.to_csv(OUT/'ch2_resource_pulse_contrasts.csv',index=False)
  M=pd.DataFrame(models);M.to_csv(OUT/'ch2_resource_pulse_cv.csv',index=False)
  print('\nCONTRASTS\n', C[['species','scope','contrast','RR','CI_lo','CI_hi','p','n_informative_siteyear','n_sites']].round(4).to_string(index=False))
  print('\nCV\n',M[['species','model','test_score_per_event','n_test_groups','n_test_events']].round(5).to_string(index=False))
