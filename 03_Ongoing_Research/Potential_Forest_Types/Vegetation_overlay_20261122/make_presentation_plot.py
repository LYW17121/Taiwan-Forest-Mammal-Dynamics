from pathlib import Path
import pandas as pd, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT=Path('/mnt/data/ch2_realveg_results')
R=pd.read_csv(OUT/'actual_vegetation_species_model_effects.csv')
sp=['Sambar','Muntjac','Serow','WildBoar','Macaque']
forests=['Broadleaf','Plantation','Conifer/mixed']
fig,axes=plt.subplots(1,2,figsize=(12.3,5.3),constrained_layout=True,sharey=True)
for i,expo in enumerate(['high_evi','high_irg']):
 ax=axes[i];g=R[(R.classification=='forest500')&(R.exposure==expo)]
 for k,forest in enumerate(forests):
  a=g[g.forest_type==forest].set_index('species').reindex(sp)
  sel=a.RR.notna().to_numpy();xx=a.RR.to_numpy(dtype=float)[sel]; yy=np.arange(len(sp))[sel]+(k-1)*.23
  e=np.array([xx-a.CI_low.to_numpy(dtype=float)[sel],a.CI_high.to_numpy(dtype=float)[sel]-xx])
  ax.errorbar(xx,yy,xerr=e,fmt=['o','s','^'][k],markersize=5,capsize=3,lw=1.3,label=forest)
 ax.axvline(1,color='0.5',ls='--',lw=1)
 ax.set(xscale='log',xlabel='Camera detection-rate ratio (95% CI)',title='High EVI' if i==0 else 'High IRG',yticks=np.arange(len(sp)),yticklabels=sp)
 ax.grid(axis='x',alpha=.15)
 ax.legend(title='500-m mapped forest type',fontsize=8,loc='lower right')
ax.set_ylim(-.55,len(sp)-.45)
fig.suptitle('Forest community context and vegetation-stage associations: five mammals',fontsize=13)
fig.savefig(OUT/'figure_actual_vegetation_mammal_phenophase_RR.png',dpi=190,bbox_inches='tight')
plt.close(fig)
