"""Conditional Poisson with camera-year fixed effects and (optionally) calendar month dummies.
Computes camera-cluster sandwich CIs, and training/heldout year stability for resource-stage contrasts.
"""
from ch2_resource_pulse_experiment import d, binary_fit
import numpy as np, pandas as pd
from scipy.optimize import minimize
from scipy.stats import norm
from pathlib import Path
from numpy.linalg import pinv
OUT=Path('/mnt/data')

def conditional_fit(g,features):
  g=g.loc[g.D.notna() & g.H.gt(0)].reset_index(drop=True)
  groupid,_=pd.factorize(g.siteyear)
  groupT=np.bincount(groupid,weights=g.D)
  keep=groupT[groupid]>0
  g=g.loc[keep].reset_index(drop=True)
  ids,_=pd.factorize(g.siteyear);stationids,_=pd.factorize(g.CID)
  G=ids.max()+1;S=stationids.max()+1
  X=g[features].to_numpy(float)
  Y=g.D.to_numpy(float);E=g.H.to_numpy(float)
  logE=np.log(E);T=np.bincount(ids,weights=Y,minlength=G)
  def calc(beta):
    z=X@beta+logE
    zmax=np.full(G,-np.inf);np.maximum.at(zmax,ids,z)
    exp=np.exp(z-zmax[ids]);s=np.bincount(ids,weights=exp,minlength=G)
    w=exp/s[ids]
    loss= -(Y@z)+T@(zmax+np.log(s))
    grad=-X.T@(Y-T[ids]*w)
    return loss, grad,w
  def f(beta):
    loss,grad,_=calc(beta)
    return loss,grad
  res=minimize(f,np.zeros(len(features)),jac=True,method='L-BFGS-B',options={'maxiter':300,'ftol':1e-12,'gtol':1e-8})
  beta=res.x
  _,_,w=calc(beta)
  Trow=T[ids];v=Trow*w
  H=X.T@(v[:,None]*X)
  GX=np.zeros((G,len(features)))
  np.add.at(GX,ids,w[:,None]*X)
  H -= (GX*T[:,None]).T@GX
  U=np.zeros((S,len(features)))
  np.add.at(U,stationids,(Y-v)[:,None]*X)
  IH=pinv(H,rcond=1e-12)
  cov=IH@(U.T@U)@IH*(S/(S-1))
  se=np.sqrt(np.maximum(0,np.diag(cov)))
  return dict(beta=beta,se=se,cov=cov,sites=S,groups=G,n_month=len(g),events=Y.sum(),success=res.success)

if __name__=='__main__':
  rows=[]
  for sp in ['Sambar','Muntjac','Serow','WildBoar','Macaque']:
   for era in ['full','2015_2021','2022_2024']:
    base=d[d.species.eq(sp)].copy()
    if era=='2015_2021':base=base[base.year<=2021].copy()
    if era=='2022_2024':base=base[base.year>=2022].copy()
    for m in range(2,13):base[f'm{m}']=(base.month==m).astype(float)
    calendar=[f'm{m}' for m in range(2,13)]
    for exposure in ['high_evi','high_irg','post_peak_1_2']:
     for adjusted in [False,True]:
      feat=(calendar if adjusted else [])+[exposure]
      out=conditional_fit(base,feat)
      b,se=out['beta'][-1],out['se'][-1]
      rows.append({'species':sp,'era':era,'contrast':exposure,'calendar_adjusted':adjusted,'RR':np.exp(b),'low':np.exp(b-1.96*se),'high':np.exp(b+1.96*se),'p':2*norm.sf(abs(b/se)),'n_sites':out['sites'],'n_site_years':out['groups'],'n_months':out['n_month'],'total_events':out['events'],'converged':out['success']})
      print(sp,era,exposure,'calendar+' if adjusted else 'stratum only',round(np.exp(b),3),round(2*norm.sf(abs(b/se)),5),flush=True)
  pd.DataFrame(rows).to_csv(OUT/'ch2_resource_pulse_robustness.csv',index=False)
