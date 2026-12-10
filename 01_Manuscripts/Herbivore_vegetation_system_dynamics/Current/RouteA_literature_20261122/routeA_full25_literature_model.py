#!/usr/bin/env python3
"""REPRODUCIBLE, UNCALIBRATED 25-STOCK trait-pattern system dynamics experiments.
Five altitude zones × (three herbivore functional-type populations + two vegetation pools).
Taiwan camera RAI provides seasonal profile AND bounded annual DETECTION-rate trend
as a hypothetical pressure modifier, NOT population density or demographic growth.
Taiwan MODIS IRG provides vegetation-phenology forcing shape, NOT biomass growth.
Trait allometry exponent 0.76 is from Clauss et al. (2007); synthetic reference masses,
forage preferences, biological rate parameters are HYPOTHETICAL, NOT calibrated.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import qmc, spearmanr
import json

ROOT=Path(__file__).parent
OUT=ROOT/'RouteA_Literature_Updated_20261122'
OUT.mkdir(exist_ok=True)
SPEC=['Sambar','Muntjac','Serow']
ZONES=['E1','E2','E3','E4','E5']
ZS={s:i for i,s in enumerate(ZONES)}
SS={s:i for i,s in enumerate(SPEC)}
# Model archetypes, NOT verified body masses or observed food-ration estimates
M_REF=np.array([150.0,10.0,30.0]) # kg illustrative centers within sourced Taiwan mass bands, not sex-specific mean
W_REF=np.array([[0.65,0.35],[0.87,0.13],[0.60,0.40]]) # exploratory preference for soft vs mature
B_REF=np.array([(.175-np.log(.93))/12.,(np.log(1.125)-np.log(.91))/12.,(np.log(1.11)-np.log(.92))/12.]) # derived bridging coefficients, NOT observed births
D_REF=-np.log(np.array([0.93,0.91,0.92]))/12.0 # annual adult survival from cross-ungulate modeled trait reference; proxy, NOT whole population

# Data construction (unambiguous station/year/month merge)
raw=pd.read_csv(ROOT/'animal_RAI_2015_2024_monthly_long_v3(2).csv',usecols=['species','CID','alt_zone','year','month','D','H','valid_obs_species'])
raw=raw[raw.species.isin(SPEC)&raw.year.between(2016,2023)&raw.valid_obs_species.fillna(False)&(raw.H>0)&(raw.D>=0)].copy()
raw['mon_valid']=raw.groupby(['species','CID','year'])['month'].transform('nunique')
raw=raw[raw.mon_valid>=9].copy()
rg=pd.read_csv(ROOT/'CTS_IRG_monthly_EVI_based_fitOK(3).csv',usecols=['station_id','year','month','IRG_pos_month','ALT_zone'])
rg=rg[rg.year.between(2016,2023)]
# zone from camera station (the same analysis unit as RAI); enforce valid same camera-id join
joined=raw.merge(rg,left_on=['CID','year','month'],right_on=['station_id','year','month'],how='inner',validate='many_to_one')
joined=joined[joined.alt_zone.isin(ZONES)].copy()
joined['IRG_pos_month']=joined.IRG_pos_month.clip(lower=0)
# seasonality from effort-weighted camera detection ratios, no pooling absolute across species
agg=joined.groupby(['species','alt_zone','month'],observed=True).agg(D=('D','sum'),H=('H','sum'),n=('CID','size')).reset_index()
agg['relative_camera_rate']=2400*agg.D/agg.H
u=np.ones((5,3,12),float)
count=np.zeros((5,3),int)
for sp in SPEC:
 for z in ZONES:
  a=agg[(agg.species==sp)&(agg.alt_zone==z)].set_index('month')
  v=np.array([float(a.loc[m,'relative_camera_rate']) if m in a.index else 0 for m in range(1,13)])
  if v.sum()>0: v=v/(v.mean())
  u[ZS[z],SS[sp]]=v
  count[ZS[z],SS[sp]]=int(a['n'].sum())
# Vegetation forcing from ALL REMOTE-SENSING stations, rather than species-conditioned matches
# Then make monthly climate time series and a post-2023 12-month climatological repetition.
rg['zone']=rg.ALT_zone.str.extract(r'^(E[1-5])')[0]
rg=rg[rg.zone.isin(ZONES)&rg.IRG_pos_month.notna()]
g_raw=rg.groupby(['zone','year','month'],observed=True).agg(mean_irg=('IRG_pos_month','mean'),n_sites=('station_id','nunique')).reset_index()
G=np.ones((5,300),float); irg_season=np.ones((5,12),float)
for z in ZONES:
 zz=g_raw[g_raw.zone==z]
 clim=np.array([float(zz[zz.month==m].mean_irg.mean()) for m in range(1,13)])
 mean_all=clim.mean(); irg_season[ZS[z]]=(clim/mean_all)
 for m_idx in range(300):
  year=2016+m_idx//12;month=m_idx%12+1
  if year<=2023:
   rows=zz[(zz.year==year)&(zz.month==month)]
   factor=float(rows.mean_irg.iloc[0])/mean_all if len(rows) else irg_season[ZS[z],month-1]
  else:factor=irg_season[ZS[z],month-1]
  # positive, bounded *candidate* multiplier; no direct IRG -> biomass conversion
  G[ZS[z],m_idx]=0.40+0.60*np.clip(factor,0,2.5)
slopes=pd.read_csv(ROOT/'Table_zone_slopes_main_for_manuscript_v3(2).csv')
BETA=np.zeros((5,3),float); CIlo=BETA.copy(); CIhi=BETA.copy()
for _,r in slopes[slopes.species.isin(SPEC)].iterrows():
 z,s=ZS[r.Zone],SS[r.species]
 BETA[z,s]=r.slope_log_RAI_per_year
 CIlo[z,s]=r.slope_ci_low;CIhi[z,s]=r.slope_ci_high

profile=[]
for z in ZONES:
 for sp in SPEC:
  zi,si=ZS[z],SS[sp]
  profile.append({'zone':z,'species':sp,'site_months':count[zi,si],
                  'IRG_peak_month':int(irg_season[zi].argmax()+1),
                  'camera_peak_month':int(u[zi,si].argmax()+1),
                  'beta_log_RAI_plus1':BETA[zi,si],
                  'beta_low95':CIlo[zi,si],'beta_high95':CIhi[zi,si]})
pd.DataFrame(profile).to_csv(OUT/'01_taiwan_empirical_inputs.csv',index=False)

# Growth and consumption are dimensionless stock/month; all N and R standardized.
# sample axis n, zone axis 5, species axis 3, resource axis 2.
base=dict(q0=0.016,rP=0.125,rM=0.050,hC=0.22,hF=0.35,mat=0.025,
          lossP=0.007,lossM=0.016,birth_scale=1.,death_scale=1.,
          dscarcity=0.012,hunt=0.002,K_N=2.7,selectivity=0.,
          allom_exp=0.76,movement=0.,gamma=0.5,climate=1.,
          initialN=1.,cap=1.0,
          mass_Sambar=150.,mass_Muntjac=10.,mass_Serow=30.,
          b_Sambar=float(B_REF[0]),b_Muntjac=float(B_REF[1]),b_Serow=float(B_REF[2]),
          d_Sambar=float(D_REF[0]),d_Muntjac=float(D_REF[1]),d_Serow=float(D_REF[2]))

def baseline_weights(sel):
 # sel shape (samples,) and returns (samples,3,2)
 w=np.broadcast_to(W_REF[None,:,:],(len(sel),3,2)).copy()
 w[:,:,0]=np.clip(w[:,:,0]+sel[:,None],0.05,0.98)
 w[:,:,1]=1-w[:,:,0]
 return w

def param_samples(n=300,seed=20261122):
 # Explicitly exploratory ranges, not measured credibility intervals.
 names=['q0','rP','rM','hC','hF','mat','lossM','birth_scale','selectivity','initialN','allom_exp']
 ranges=[(.006,.033),(.070,.200),(.025,.085),(.14,.42),(.18,.70),(.012,.045),(.008,.038),(.70,1.30),(-.14,.11),(.65,1.40),(.70,.82)]
 lhs=qmc.LatinHypercube(d=len(names),seed=seed).random(n)
 arr={key:low+(hi-low)*lhs[:,j] for j,(key,(low,hi)) in enumerate(zip(names,ranges))}
 return arr, names,ranges

def _params(n,overrides=None,parray=None):
 params={k:np.repeat(float(v),n) for k,v in base.items()}
 if parray:
  for k,v in parray.items():params[k]=np.array(v,float)
 if overrides:
  for k,v in overrides.items():params[k]=np.repeat(float(v),n) if np.ndim(v)==0 else np.asarray(v,dtype=float)
 return params

def simulate(n=1,parray=None,overrides=None,scheme='saturating',resource_feedback=True,
             dt=0.25,yrs=25, save_trajectory=False,ci='point',homogenize_traits=False):
 """Euler deterministic 25-state within-zone coupling. Optional adjacent dispersal conserves sum_z N.
 The enforced nonnegativity is numerical safety; diagnostics report every limitation.
 """
 pars=_params(n,overrides,parray); number=int(np.rint(12*yrs/dt))
 nn=pars['initialN'][:,None,None]/3*np.ones((n,5,3))
 rr=np.empty((n,5,2));rr[:,:,0]=.35;rr[:,:,1]=.40
 selected=baseline_weights(pars['selectivity'])
 # Exponent trait relation: q_s proportional to (M_ref/35)^b; reference masses synthetic
 masses=np.stack([pars['mass_Sambar'],pars['mass_Muntjac'],pars['mass_Serow']],axis=1)
 qscale=(masses/30.)**pars['allom_exp'][:,None] # relative DMI scaling only, q0 unresolved
 if homogenize_traits:
  # Counterfactual: three distinct empirical seasonal trajectories, but identical feeding traits.
  selected[:,:,:]=np.array([0.70,0.30])
  qscale[:,:]=1.0
 b0=np.stack([pars['b_Sambar'],pars['b_Muntjac'],pars['b_Serow']],axis=1)[:,None,:]*pars['birth_scale'][:,None,None]
 d0=np.stack([pars['d_Sambar'],pars['d_Muntjac'],pars['d_Serow']],axis=1)[:,None,:]*pars['death_scale'][:,None,None]
 if ci=='point':beta=BETA
 elif ci=='low':beta=CIlo
 elif ci=='high':beta=CIhi
 else:raise ValueError('ci must point,low,high')
 buffer=[]; nneg=0; max_con_loss=0; minR=rr.sum(2).copy(); stocks_history=[]
 # time averaged last three years and input-year 8, last endpoints
 sumN=np.zeros((n,5));sumR=np.zeros((n,5));tcount=0;N2023=None;R2023=None
 for step in range(number):
  time=step*dt; mi=min(299,int(np.floor(time+1e-9)))
  month=mi%12
  year_offset=min(7,mi//12) # freeze annual RAI trend after 2023; no unbounded extrapolation
  if mi<96:
   trend_yrs=mi//12
  else:trend_yrs=7
  # Behavior/relative site-use modifier; RAI is NOT N, and beta is log(RAI+1) slope.
  activity=u[:,:,month][None,:,:]*np.exp(pars['gamma'][:,None,None]*beta[None,:,:]*trend_yrs)
  activity=np.clip(activity,0,10.) # bound extreme observational extrapolations
  sel_avail=np.einsum('nzg,nkg->nzk',np.ones((n,5,3)),np.ones((n,2,3))) if False else None
  # species-specific weighted stocks: n,zone,species,resource
  wr=selected[:,None,:,:]*rr[:,:,None,:]
  S=wr.sum(3)
  # food fraction for vital rates
  food=S/(pars['hF'][:,None,None]+S+1e-12)
  if resource_feedback:
   births=b0*nn*food*np.clip(1-nn.sum(2,keepdims=True)/pars['K_N'][:,None,None],0,None)
   deaths=nn*(d0+pars['dscarcity'][:,None,None]*(1-food))
  else:
   births=b0*nn*np.clip(1-nn.sum(2,keepdims=True)/pars['K_N'][:,None,None],0,None)
   deaths=nn*d0
  hunt=pars['hunt'][:,None,None]*nn
  # access-limited, resource-saturating alternative vs linear functional response
  if scheme=='saturating': fcons=S/(pars['hC'][:,None,None]+S+1e-12)
  elif scheme=='linear': fcons=np.minimum(1,S/0.75)
  else:raise ValueError(scheme)
  consumption_total=pars['q0'][:,None,None]*qscale[:,None,:]*nn*activity*fcons
  # divide each consumer uptake into each resource pool
  consumption_per_species=consumption_total[:,:,:,None]*wr/(S[:,:,:,None]+1e-12)
  cons_pool=consumption_per_species.sum(2)
  pop_delta=births-deaths-hunt
  # explicit inter-zone movement (comparability of normalized states is scenario assumption)
  mv=pars['movement'][:,None,None]*(nn[:,1:,:]-nn[:,:-1,:])
  pop_delta[:,:-1,:]+=mv
  pop_delta[:,1:,:]-=mv
  # capacity and flows: P = fresh/young, M = mature/coarse, maturation moves P to M
  cap=np.maximum(0,1-(rr.sum(2)/pars['cap'][:,None]))
  gw=G[:,mi][None,:]*pars['climate'][:,None]
  gP=pars['rP'][:,None]*gw*(rr[:,:,0]+.06)*cap
  gM=pars['rM'][:,None]*gw*(rr[:,:,1]+.015)*cap
  maturation=pars['mat'][:,None]*rr[:,:,0]
  losses=np.stack([pars['lossP'][:,None]*rr[:,:,0],pars['lossM'][:,None]*rr[:,:,1]],axis=-1)
  grow=np.stack([gP,gM],axis=-1)
  res_delta=grow-cons_pool-losses
  res_delta[:,:,0]-=maturation
  res_delta[:,:,1]+=maturation
  # numerical safeguards: keep cumulative removed resource <= available during step
  # For dt <= .25 with these stated bounded ranges there should be no guards triggered.
  nxt_nn=nn+dt*pop_delta;nxt_rr=rr+dt*res_delta
  nneg+=int(np.count_nonzero(nxt_nn<0)+np.count_nonzero(nxt_rr<0))
  # An actual trigger signals invalid run, not silently clipped model validity.
  if np.any(nxt_nn < -1e-10) or np.any(nxt_rr < -1e-10) or np.any(nxt_rr.sum(2) > pars['cap'][:,None]+1e-8):
   raise ValueError(f'unphysical stock at month {time:.2f}; negatives {np.nanmin(nxt_nn):.3g}, {np.nanmin(nxt_rr):.3g}')
  nn=nxt_nn;rr=nxt_rr
  if step==int(12*8/dt)-1:N2023=nn.copy();R2023=rr.copy()
  minR=np.minimum(minR,rr.sum(2))
  if time>=12*(yrs-3):
   sumN+=nn.sum(2);sumR+=rr.sum(2);tcount+=1
  if save_trajectory and (step%max(1,int(round(1/dt)))==0):
   stocks_history.append((float(time/12), nn[0].copy(),rr[0].copy()))
  max_con_loss=max(max_con_loss,float((dt*cons_pool/(rr+1e-12)).max()))
 results={
 'Ntotal_final':nn.sum(2), 'Rtotal_final':rr.sum(2), 'Ntail':sumN/max(1,tcount),
 'Rtail':sumR/max(1,tcount),'minR':minR,'N2023':N2023.sum(2),'R2023':R2023.sum(2),
 'P_final':rr[:,:,0],'M_final':rr[:,:,1],
 'N_sambar':nn[:,:,0],'N_muntjac':nn[:,:,1],'N_serow':nn[:,:,2],
 'nneg':nneg,'max_dt_consumption_over_stock':max_con_loss}
 return results, stocks_history

def summaries(result,scenario,params,seed_offset=0):
 rows=[]
 for i in range(result['Ntotal_final'].shape[0]):
  for z in range(5):
   v={k:(float(x[i,z]) if hasattr(x,'shape') and len(x.shape)==2 else x) for k,x in result.items() if k not in ('nneg','max_dt_consumption_over_stock')}
   rows.append({'scenario':scenario,'sample':i+seed_offset,'zone':ZONES[z],**v,**{k:float(x[i]) for k,x in params.items()}})
 return pd.DataFrame(rows)

def main():
 print('PROFILE N =',len(profile),'matched camera month counts',count.sum())
 print('running baseline... ',flush=True)
 scenarios={'baseline':{},'no_RAI_trend':{'gamma':0},'full_RAI_trend':{'gamma':1},
            'low_productivity':{'climate':0.80},'high_hunting':{'hunt':0.010},
            'inter_zone_exchange':{'movement':0.004},'higher_consumption':{'q0':0.024}}
 rows=[];curve=None
 for label,change in scenarios.items():
  r,t=simulate(overrides=change,save_trajectory=(label=='baseline'))
  rows.append(summaries(r,label,_params(1,change)))
  if label=='baseline':curve=t
 base_df=pd.concat(rows,ignore_index=True)
 base_df.to_csv(OUT/'02_25state_reference_scenarios.csv',index=False)
 # Deterministic structural checks
 comparisons=[]
 for name,opt in [('feedback_on_saturating',{}),('feedback_off',{'resource_feedback':False}),
                  ('linear_consumption',{'scheme':'linear'}),
                  ('homogeneous_feeding_traits',{'homogenize_traits':True})]:
  r,_=simulate(**opt)
  comparisons.append(summaries(r,name,_params(1)))
 pd.concat(comparisons).to_csv(OUT/'03_structural_alternatives.csv',index=False)
 # Latin hypercube, paired outcomes (no trend / observed-derived trend) from same parameter draws
 print('running LHS structural sensitivity...',flush=True)
 parr,names,ranges=param_samples(n=320)
 sens=[]
 for scen,opt in [('trend_off',{'gamma':0.}),('trend_partial',{'gamma':0.5}),
                  ('trend_full',{'gamma':1.})]:
  o,_=simulate(n=len(parr[names[0]]),parray=parr,overrides=opt)
  sens.append(summaries(o,scen,_params(len(parr[names[0]]),opt,parr)))
 sensitivity=pd.concat(sens,ignore_index=True)
 sensitivity.to_csv(OUT/'04_uncertainty_paired_draws.csv',index=False)
 # paired contrasts and proportion of signs across 320 model parameter sets per zone
 sens_pivot=sensitivity.pivot(index=['sample','zone'],columns='scenario',values=['Rtail','Ntail','minR'])
 contrasts=[]
 for metric in ['Rtail','Ntail','minR']:
  for level in ['trend_partial','trend_full']:
   z=(sens_pivot[(metric,level)]-sens_pivot[(metric,'trend_off')]).rename('contrast').reset_index()
   z['outcome']=metric;z['comparison']=level+' minus trend_off';contrasts.append(z)
 contrasts=pd.concat(contrasts)
 contrasts.to_csv(OUT/'05_paired_trajectory_effects.csv',index=False)
 summary=contrasts.groupby(['outcome','comparison','zone']).contrast.agg(n='size',median='median',q05=lambda x:x.quantile(.05),q95=lambda x:x.quantile(.95),fraction_negative=lambda x:(x<0).mean()).reset_index()
 summary.to_csv(OUT/'06_trajectory_effect_summary.csv',index=False)
 # global sensitivity: independent LHS param ranges; Spearman PRCC-like rank correlations (NOT Sobol indices)
 rank=[]
 for zone in ZONES:
  d=sensitivity[(sensitivity.zone==zone)&(sensitivity.scenario=='trend_partial')]
  for out in ['Rtail','Ntail','minR']:
   for param in names:
    rho,p=spearmanr(d[param],d[out]);rank.append({'zone':zone,'outcome':out,'parameter':param,'spearman_rho':rho,'p_exploratory':p})
 pd.DataFrame(rank).to_csv(OUT/'07_global_rank_sensitivity.csv',index=False)
 # Robustness to slope confidence limits: use intervals as perturbation bounds (NOT parameter posterior)
 cis=[]
 for c in ['low','point','high']:
  r,_=simulate(ci=c)
  cis.append(summaries(r,'beta_'+c,_params(1)))
 pd.concat(cis).to_csv(OUT/'08_RAI_slope_interval_scenarios.csv',index=False)
 # timestep convergence and resource-conservation sanity check
 check=[]
 for dt in [0.50,0.25,0.125,0.0625]:
  r,_=simulate(dt=dt)
  for z,zz in enumerate(ZONES):check.append({'dt_month':dt,'zone':zz,'Rtail':float(r['Rtail'][0,z]),'Ntail':float(r['Ntail'][0,z]),'finalR':float(r['Rtotal_final'][0,z]),'finalN':float(r['Ntotal_final'][0,z]),'negative_stock_count':r['nneg']})
 pd.DataFrame(check).to_csv(OUT/'09_timestep_checks.csv',index=False)
 # No herbivores / no grazing: resource stock should not exceed carrying capacity, consumption 0
 r0,_=simulate(overrides={'initialN':0})
 meta={
  'input_site_months_total':int(count.sum()),'species':SPEC,'zones':ZONES,
  'reference_scenarios':len(base_df),'sample_sets_per_scenario':len(parr['q0']),
  'LHS_scenarios':3,'LHS_draws_zone_scenario':len(sensitivity),
  'no_herbivores_Rtail':r0['Rtail'][0].tolist(),
  'zero_state_herbivores_Ntail':r0['Ntail'][0].tolist(),
  'baseline_parameter_values':base,'sampling_ranges':{k:list(map(float,p)) for k,p in zip(names,ranges)},
  'synthetic_reference_masses_kg':M_REF.tolist(),
  'source_exponent_Clauss_2007':0.76,
  'input_caveat':'RAI trends are log(RAI+1) observation-index slopes; use as external activity-trend scenario, NOT N growth.',
  'resource_caveat':'R are normalized hypothetical resources, IRG normalized phenology only, not forage biomass.',
 }
 (OUT/'00_model_provenance.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
 # model diagnostic figures without hard-coded colors
 pns=np.array([x[1].sum(1) for x in curve]); prs=np.array([x[2].sum(1) for x in curve]);tt=np.array([x[0] for x in curve]);
 fig,axs=plt.subplots(2,1,figsize=(10.3,7.2),sharex=True)
 for z,zz in enumerate(ZONES):
  axs[0].plot(tt,pns[:,z],label=zz);axs[1].plot(tt,prs[:,z],label=zz)
 axs[0].set(ylabel='Total herbivore state N (relative)',title='25-state coupled reference: five elevation zones')
 axs[1].set(xlabel='Model years (2016 origin)',ylabel='Total resource state R (relative)')
 axs[0].legend(ncol=5,fontsize=8);axs[1].axvline(8,ls='--',color='0.35',lw=1);axs[0].axvline(8,ls='--',color='0.35',lw=1)
 for a in axs:a.grid(alpha=.17)
 fig.tight_layout();fig.savefig(OUT/'Figure_1_25stock_trajectories.png',dpi=170);plt.close(fig)
 # direct baseline vs no trend contrast at end by zone, pairs
 b=base_df.pivot(index='zone',columns='scenario',values='Rtail').loc[ZONES]
 fig,ax=plt.subplots(figsize=(9,4.4));xx=np.arange(5)
 ax.plot(xx,b['baseline'],marker='o',label='RAI-trend modifier γ=0.5')
 ax.plot(xx,b['no_RAI_trend'],marker='s',label='No interannual RAI modifier γ=0')
 ax.set(xticks=xx,xticklabels=ZONES,ylabel='Mean R (last three simulated years)',title='Empirical trend-pattern forcing: reference settings')
 ax.legend(fontsize=8);ax.grid(alpha=.16)
 fig.tight_layout();fig.savefig(OUT/'Figure_2_observational_trend_contrast.png',dpi=170);plt.close(fig)
 # uncertainty paired differences violin/box by zone
 sc=summary[(summary.outcome=='Rtail')&(summary.comparison=='trend_partial minus trend_off')]
 vals=[contrasts[(contrasts.outcome=='Rtail')&(contrasts.comparison=='trend_partial minus trend_off')&(contrasts.zone==z)].contrast.values for z in ZONES]
 fig,ax=plt.subplots(figsize=(9.5,5.1));ax.boxplot(vals,tick_labels=ZONES,showfliers=False);ax.axhline(0,ls='--',lw=1,color='0.35');ax.set(ylabel='Paired ΔRtail: γ=0.5 minus γ=0',title='Uncertainty across 320 exploratory parameter draws per zone');ax.grid(axis='y',alpha=.18)
 fig.tight_layout();fig.savefig(OUT/'Figure_3_paired_uncertainty.png',dpi=170);plt.close(fig)
 # marginal sensitivity heatmap (spearman) all 5 zone rows, 11 parameter cols
 d=pd.read_csv(OUT/'07_global_rank_sensitivity.csv');d=d[d.outcome=='Rtail'].pivot(index='zone',columns='parameter',values='spearman_rho').loc[ZONES,names]
 fig,ax=plt.subplots(figsize=(12,4.7));im=ax.imshow(d.values,vmin=-1,vmax=1,cmap='coolwarm');ax.set_xticks(range(len(names)),names,rotation=42,ha='right');ax.set_yticks(range(5),ZONES);fig.colorbar(im,ax=ax,shrink=.8,label='Spearman rank correlation (not a Sobol index)');ax.set_title('Global rank sensitivity under all exploratory parameter ranges');fig.tight_layout();fig.savefig(OUT/'Figure_4_global_rank_sensitivity.png',dpi=170);plt.close(fig)
 # cross-functional-type representation under one elevation for baseline
 fig,axes=plt.subplots(2,1,figsize=(9.6,6.7),sharex=True);j=3
 for s,ss in enumerate(SPEC):axes[0].plot(tt,[x[1][j,s] for x in curve],label=ss)
 for k,lab in enumerate(['Palatable / young','Mature / less palatable']):axes[1].plot(tt,[x[2][j,k] for x in curve],label=lab)
 axes[0].legend(fontsize=8);axes[0].set_ylabel('Normalized functional-type N')
 axes[1].legend(fontsize=8);axes[1].set_ylabel('Normalized vegetation pool R');axes[1].set_xlabel('Model years (2016 origin)')
 for ax in axes:ax.grid(alpha=.17);ax.axvline(8,ls='--',lw=1,color='0.35')
 fig.suptitle('E4: interacting functional types and two vegetation pools');fig.tight_layout();fig.savefig(OUT/'Figure_5_E4_functional_pools.png',dpi=170);plt.close(fig)
 print('DONE reference',base_df[['zone','scenario','Rtail','Ntail']].round(4).to_string(index=False));print('summary Rtail',sc.round(4).to_string(index=False));print('metainfo',meta['LHS_draws_zone_scenario'])




LITERATURE_SOURCES={
 'Clauss2007':'https://pubmed.ncbi.nlm.nih.gov/17643330/',
 'TaiwanSambarMass':'https://scitechvista.nat.gov.tw/Article/C000009/detail?ID=55cce262-3134-4c06-b065-20afe31d4d6',
 'TaiwanMuntjacMass':'https://www.nricm.edu.tw/gtcm/animals/spage29b1.html?mylang=&pageno=16&subno=25',
 'TaiwanSerowMass':'https://kmweb.moa.gov.tw/subject/subject.php?id=10407',
 'Traill2021':'https://doi.org/10.1002/ecy.3289',
 'SambarAustralia2020':'https://pubmed.ncbi.nlm.nih.gov/33166829/',
 'SambarTaiwan2009':'https://pubmed.ncbi.nlm.nih.gov/19167746/',
 'MuntjacWaeber2013':'https://doi.org/10.1002/jwmg.530',
 'MuntjacTaiwan2017':'https://kmweb.moa.gov.tw/knowledgebase.php?id=392021',
 'SerowTaipeiZoo':'https://www.zoo.gov.taipei/News_Content.aspx?n=BD065B2FA7782989&s=42112D6B89D0E2B2&sms=72544237BBE4C5F6'
}

# Evidence-aware ranges. A publication's point estimates are not confidence intervals.
# 2021 generalized 25/100/400-kg IPM is not calibrated to 10-kg muntjac or Taiwan serow.
# λ=1.11--1.14 is a scenario envelope over IPM archetypes, NOT a species-specific estimate.
# S=0.91--0.93 are IPM estimates for adult survival across archetypes, NOT observed N mortality.
# b=(r - log(S))/12 is a LOW-DENSITY, MAXIMUM-RESOURCE bridging identity of this
# unstructured stock equation, NOT an observed birth rate; food and K terms lower net growth.
RANGES={
 'mass_Sambar':(80.,200.),'mass_Muntjac':(8.,12.),'mass_Serow':(25.,35.),
 'annual_adult_survival_proxy':(.91,.93),
 'sambar_r_per_year':(.14,.21),
 'other_lambda_trait_envelope':(1.11,1.14),
 'allom_exp':(.75,.76),
 'q0_unidentified':(.006,.033),
}

def make_literature_draws(n=192, seed=20261122):
 lhs=qmc.LatinHypercube(d=11,seed=seed).random(n)
 def scale(i,lo,hi): return lo+(hi-lo)*lhs[:,i]
 masses={
   'mass_Sambar':scale(0,80,200),
   'mass_Muntjac':scale(1,8,12),
   'mass_Serow':scale(2,25,35),
 }
 # independently vary adult survival reference, not posterior credible intervals
 surv=np.stack([scale(3,.91,.93),scale(4,.91,.93),scale(5,.91,.93)],axis=1)
 rn=np.stack([scale(6,.14,.21),
              np.log(scale(7,1.11,1.14)),
              np.log(scale(8,1.11,1.14))],axis=1)
 deaths=-np.log(surv)/12
 births=(rn-np.log(surv))/12
 arr=dict(masses)
 for j,sp in enumerate(SPEC):
  arr['b_'+sp]=births[:,j]
  arr['d_'+sp]=deaths[:,j]
 # 0.75 is theoretical metabolic scaling and 0.76 is fitted interspecific DMI exponent.
 arr['allom_exp']=scale(9,.75,.76)
 # q0 cannot be sourced in normalized units; this range is the ORIGINAL exploration.
 arr['q0']=scale(10,.006,.033)
 return arr

def run_literature():
 OUT.mkdir(exist_ok=True)
 import time
 print('Running traceability-aware 25-stock literature-prior scenarios...',flush=True)
 # baseline old defaults (runs with the source-backed central replacement)
 baseline,_=simulate(overrides={'gamma':.5})
 no_trend,_=simulate(overrides={'gamma':0.})
 structural,_=simulate(overrides={'gamma':.5},resource_feedback=False)
 refs=pd.concat([
   summaries(baseline,'literature_center_gamma_0.5',_params(1)),
   summaries(no_trend,'literature_center_gamma_0',_params(1,{'gamma':0.})),
   summaries(structural,'literature_center_no_food_feedback',_params(1))
 ],ignore_index=True)
 refs.to_csv(OUT/'01_literature_central_scenarios.csv',index=False)
 n=192
 draws=make_literature_draws(n)
 df_draws=pd.DataFrame(draws)
 df_draws.insert(0,'sample',np.arange(n))
 df_draws.to_csv(OUT/'02_source_aware_parameter_draws.csv',index=False)
 results=[]
 for gamma in [0.,0.5]:
  p=dict(draws)
  r,_=simulate(n=n,parray=p,overrides={'gamma':gamma})
  results.append(summaries(r,'gamma_%.1f'%gamma,_params(n,{'gamma':gamma},p)))
 samples=pd.concat(results,ignore_index=True)
 samples.to_csv(OUT/'03_source_aware_model_results.csv',index=False)
 d=samples.pivot(index=['sample','zone'],columns='scenario',values='Rtail')
 dif=(d['gamma_0.5']-d['gamma_0.0']).rename('delta_Rtail').reset_index()
 summ=dif.groupby('zone').delta_Rtail.agg(n='size',median='median',q05=lambda v:v.quantile(.05),q95=lambda v:v.quantile(.95),share_negative=lambda v:(v<0).mean()).reset_index()
 summ.to_csv(OUT/'04_paired_effects.csv',index=False)
 refs_summary=refs[['zone','scenario','Ntail','Rtail','minR']].copy()
 refs_summary.to_csv(OUT/'05_central_summary.csv',index=False)
 diag=[]
 for dt in [.5,.25,.125]:
  v,_=simulate(dt=dt)
  for j,z in enumerate(ZONES):diag.append({'dt_month':dt,'zone':z,'Rtail':float(v['Rtail'][0,j]),'Ntail':float(v['Ntail'][0,j]),'negative_stock_count':v['nneg']})
 pd.DataFrame(diag).to_csv(OUT/'06_timestep_checks.csv',index=False)
 # outputs: names, formula, type, source, caution and a plain-UTF report
 audit={
   'reference_mass_center_kg':M_REF.tolist(),
   'reference_mass_ranges_kg':{s:[float(RANGES['mass_'+s][0]),float(RANGES['mass_'+s][1])] for s in SPEC},
   'annual_adult_survival_trait_center':[.93,.91,.92],
   'monthly_death_proxy':D_REF.tolist(),
   'monthly_potential_birth_proxy':B_REF.tolist(),
   'sampled_draws':n,'paired_scenarios':2,
   'sources':LITERATURE_SOURCES,'draw_ranges':RANGES,
   'unsupported_parameters_left_unreplaced':['q0 normalized consumption amplitude','hC resource half-saturation','hF food-demographic response','dscarcity additional starvation hazard','K_N','W_REF preferences','resource growth rates, maturation and losses','hunting','movement'],
   'warnings':['Adult survival is not whole-population survival','Rusa r is observed in introduced Australia not Taiwan','Generalized 25kg ungulate extrapolated to 8-12kg muntjac','Model adult recruitment rates are derived bridging coefficients not directly observed births','Normalized intake amplitude q0 cannot be determined from kg dry matter without independently estimated N and R stock scaling'],
 }
 (OUT/'00_audit.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding='utf-8')
 print('CENTER:',refs_summary.round(4).to_string(index=False),flush=True)
 print('PAIRED:',summ.round(5).to_string(index=False),flush=True)
 print('DONE',OUT)

if __name__=='__main__':run_literature()
