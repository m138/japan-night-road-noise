"""Does the effect of random placement depend on the size of the small area? Small-area comparison of the national model (random placement)
with the facade model (10 dB screening) in Osaka, Hyogo and Wakayama, by quintile of small-area polygon size (population-weighted)."""
import os
import pandas as pd, numpy as np, geopandas as gpd, sys, warnings; warnings.filterwarnings('ignore'); NAT=sys.argv[1] if len(sys.argv)>1 else 'nat_main'
rows=[]
for pc in ('27','28','30'):
    N=pd.read_parquet(os.path.expanduser(f'~/out/{NAT}/rec_{pc}.parquet')); N['L']=np.where(N.E>0,10*np.log10(np.maximum(N.E,1e-30)),np.nan)
    Dt=pd.read_parquet(os.path.expanduser(f'~/out/detailed/receptors_{pc}.parquet'))
    A=gpd.read_file(os.path.expanduser(f'~/data/estat_all/shp/r2ka{pc}.shp')); A=A[A.HCODE==8101]; A['area']=A.to_crs(6677).area
    A=A.groupby('KEY_CODE').agg(area=('area','sum'),pop=('JINKO','sum'))
    f=lambda w,L,t: (w*(L>=t)).sum()/w.sum()*100
    n=N.groupby('KEY_CODE').apply(lambda d: pd.Series({'n55':f(d.w,d.L,55),'n60':f(d.w,d.L,60),'n65':f(d.w,d.L,65)}),include_groups=False)
    d=Dt.groupby('KEY_CODE').apply(lambda d: pd.Series({'d55':f(d['pop'],d.Ln_A10,55),'d60':f(d['pop'],d.Ln_A10,60),'d65':f(d['pop'],d.Ln_A10,65),'grid':(d['pop']*(d.kind=='grid')).sum()/d['pop'].sum()}),include_groups=False)
    X=A.join(n,how='inner').join(d,how='inner'); X['pref']=pc; rows.append(X)
X=pd.concat(rows); X=X[X['pop']>0]
X['q']=pd.qcut(X.area.rank(method='first'),5,labels=['Q1 smallest','Q2','Q3','Q4','Q5 largest'])
wm=lambda g,c: np.average(g[c],weights=g['pop'])
T=X.groupby('q',observed=True).apply(lambda g: pd.Series({'n_areas':len(g),'median_area_ha':g.area.median()/1e4,'pop_m':g['pop'].sum()/1e6,
   'nat_p55':wm(g,'n55'),'fac_p55':wm(g,'d55'),'nat_p60':wm(g,'n60'),'fac_p60':wm(g,'d60'),'nat_p65':wm(g,'n65'),'fac_p65':wm(g,'d65'),'grid_share':wm(g,'grid')}),include_groups=False)
T['diff_p55']=T.nat_p55-T.fac_p55; T['diff_p60']=T.nat_p60-T.fac_p60; T['diff_p65']=T.nat_p65-T.fac_p65
print(T.round(2).to_string()); T.round(3).to_csv(os.path.expanduser('~/out/rev2/a2_by_polygon_size_')+NAT+'.csv')
# same, restricted to small areas with complete building data (no grid)
Y=X[X.grid==0]; T2=Y.groupby('q',observed=True).apply(lambda g: pd.Series({'n_areas':len(g),'nat_p60':wm(g,'n60'),'fac_p60':wm(g,'d60'),'nat_p55':wm(g,'n55'),'fac_p55':wm(g,'d55')}),include_groups=False)
print('complete building data only'); print(T2.round(2).to_string())
