"""Reproducible vegetation overlay using user-supplied 2012 Taiwanese vegetation shapefile and camera stations.
Source vegetation: ACO0301000011021.shp, EPSG:3826. Analysis site buffer 500 m.
No coordinates exported to public figures by default.
"""
import os, time
import pandas as pd, numpy as np, geopandas as gpd, shapely
from shapely import make_valid
from pathlib import Path
T=time.time(); root=Path('/mnt/data'); out=root/'ch2_realveg_results';out.mkdir(exist_ok=True)
veg=gpd.read_file(root/'ACO0301000011021.shp',columns=['FORMATION','編碼','CLASS','SUBCLASS','ALTI_ZONE'])
sites=gpd.read_file(root/'ch2_camera_sites_epsg3826.gpkg')
assert veg.crs.to_epsg()==sites.crs.to_epsg()==3826
print('Loaded vegetation',len(veg),'stations',len(sites),flush=True)
base=sites[['CID','alt_m','prior_alt_zone','phenoregime','geometry']].copy()
pt=gpd.sjoin(base,veg,how='left',predicate='intersects')
assert len(pt)==len(sites)
pt=pt.rename(columns={'FORMATION':'point_FORMATION','CLASS':'point_CLASS','SUBCLASS':'point_SUBCLASS','編碼':'point_CODE','ALTI_ZONE':'point_ALTI_ZONE'})
pt_table=pt.drop(columns=['geometry','index_right']).copy()
pt_table.to_csv(out/'station_point_vegetation_join.csv',index=False,encoding='utf-8-sig')
print('Point matches',pt.point_FORMATION.notna().sum(),flush=True)
buff=base[['CID','geometry']].copy();buff.geometry=buff.buffer(500)
# Candidate polygons via R-tree
cands=gpd.sjoin(buff,veg,how='inner',predicate='intersects')
print('Buffer candidate intersection pairs',len(cands),'time',round(time.time()-T,1),flush=True)
idxb=cands.index.to_numpy();idxv=cands.index_right.to_numpy()
# Fix only selected shapes, and calculate planar intersections in EPSG:3826
ug=np.unique(idxv)
fixed_veg={i:make_valid(veg.geometry.iloc[i]) if not veg.geometry.iloc[i].is_valid else veg.geometry.iloc[i] for i in ug}
areas=[]
for j,(i,k) in enumerate(zip(idxb,idxv)):
 try: area=buff.geometry.iloc[i].intersection(fixed_veg[k]).area
 except Exception as e:
  area=make_valid(buff.geometry.iloc[i]).intersection(fixed_veg[k]).area
 areas.append(area)
 if (j+1)%2000==0:print('  computed',j+1,'/',len(idxb),flush=True)
cands=cands.drop(columns=['geometry']).copy()
cands['intersect_area_m2']=areas
cands=cands.loc[cands.intersect_area_m2>0]
print('Intersections nonzero',len(cands),'time',round(time.time()-T,1),flush=True)
com=(cands.groupby(['CID','FORMATION','CLASS','SUBCLASS'],as_index=False,dropna=False).intersect_area_m2.sum())
cover=com.groupby('CID',as_index=False).intersect_area_m2.sum().rename(columns={'intersect_area_m2':'mapped_area_m2'})
cover['mapped_fraction_500m']=np.minimum(1,cover.mapped_area_m2/(np.pi*500**2))
com=com.merge(cover[['CID','mapped_area_m2']],on='CID')
com['share_mapped']=com.intersect_area_m2/com.mapped_area_m2
com['share_full_500m']=com.intersect_area_m2/(np.pi*500**2)
com.sort_values(['CID','intersect_area_m2'],ascending=[True,False]).to_csv(out/'station_500m_vegetation_composition.csv',index=False,encoding='utf-8-sig')
dom=com.sort_values(['CID','intersect_area_m2'],ascending=[True,False]).drop_duplicates('CID')
dom=dom[['CID','FORMATION','CLASS','SUBCLASS','intersect_area_m2','share_mapped','share_full_500m']].rename(columns={'FORMATION':'dominant_FORMATION','CLASS':'dominant_CLASS','SUBCLASS':'dominant_SUBCLASS','intersect_area_m2':'dominant_area_m2','share_mapped':'dominant_share_mapped','share_full_500m':'dominant_share_500m'})
final=sites.drop(columns='geometry').merge(pt_table[['CID','point_FORMATION','point_CLASS','point_SUBCLASS','point_CODE']],on='CID').merge(dom,on='CID',how='left').merge(cover[['CID','mapped_fraction_500m']],on='CID',how='left')
final['mapped_fraction_500m']=final.mapped_fraction_500m.fillna(0)
# Ecologically grounded broad groups without imputing unmapped sites.
def group(f):
 if not isinstance(f,str):return 'Unmapped'
 if f in ['人工林']:return 'Plantation'
 if f in ['竹林']:return 'Bamboo forest'
 if f in ['耕地','公園、墓地']:return 'Agriculture / managed'
 if '灌叢' in f:return 'Shrubland'
 if '針闊葉' in f:return 'Mixed conifer–broadleaf'
 if '針葉' in f:return 'Conifer forest'
 if '闊葉' in f or f in ['熱帶海岸林']:return 'Broadleaf forest'
 if '草本' in f:return 'Herbaceous vegetation'
 return 'Other mapped'
final['point_habitat']=final.point_FORMATION.map(group)
final['dominant_habitat']=final.dominant_FORMATION.map(group)
final['habitat_primary']=np.where((final.mapped_fraction_500m>=0.5)&(final.dominant_share_mapped>=0.5),final.dominant_habitat,'Mixed / insufficiently mapped')
final['habitat_reason']=np.select([final.mapped_fraction_500m<.5,final.dominant_share_mapped<.5],['Low map coverage','No majority dominant habitat'],default='Majority mapped habitat')
final.to_csv(out/'station_vegetation_final_classified.csv',index=False,encoding='utf-8-sig')
print('500m covered stations', (final.mapped_fraction_500m>0).sum(),'full map >=50%',(final.mapped_fraction_500m>=.5).sum())
for col in ['point_habitat','dominant_habitat','habitat_primary','habitat_reason']:
 print('\n',col,'\n',final[col].value_counts(dropna=False).to_string())
print('\nCOVERAGE SUMMARY',final.mapped_fraction_500m.describe().round(3).to_string())
print('FINAL columns:',final.columns.tolist())
