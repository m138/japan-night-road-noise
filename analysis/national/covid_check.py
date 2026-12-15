"""Were the census counts made during the 2021 state of emergency? Compare cross-validated residuals (gen roads) by count period, within regional blocks."""
import os
import pandas as pd, numpy as np, geopandas as gpd, sys
sys.path.insert(0,os.path.expanduser('~/noise_lib')); import noise_lib as nl
G=gpd.read_parquet(os.path.expanduser('~/data/geo/traffic_census_2021_converted.parquet'))
d=pd.DataFrame({'sid':G.census.astype(str),'pref':G['市区町村コード'].astype(str).str.zfill(5).str[:2],
  'du':pd.to_datetime(G['上り／交通量観測年月日'].astype(str).str[:8],format='%Y%m%d',errors='coerce'),
  'dd':pd.to_datetime(G['下り／交通量観測年月日'].astype(str).str[:8],format='%Y%m%d',errors='coerce')}).drop_duplicates('sid')
d['date']=d[['du','dd']].min(axis=1)
# 4th state of emergency (2021): start dates by prefecture; all ended 30 Sep 2021 (Miyagi and Okayama 12 Sep)
st={'13':'2021-07-12','47':'2021-05-23','11':'2021-08-02','12':'2021-08-02','14':'2021-08-02','27':'2021-08-02',
    '08':'2021-08-20','09':'2021-08-20','10':'2021-08-20','22':'2021-08-20','26':'2021-08-20','28':'2021-08-20','40':'2021-08-20',
    '01':'2021-08-27','04':'2021-08-27','21':'2021-08-27','23':'2021-08-27','24':'2021-08-27','25':'2021-08-27','33':'2021-08-27','34':'2021-08-27'}
en={p:('2021-09-12' if p in ('04','33') else '2021-09-30') for p in st}
s=d.pref.map(st); e=d.pref.map(en)
d['period']=np.where(d.date.dt.year<2021,'before 2021 (pre-pandemic count)',
            np.where(s.notna()&(d.date>=pd.to_datetime(s))&(d.date<=pd.to_datetime(e)),'2021, during state of emergency',
            np.where(d.date.notna(),'2021-22, not during state of emergency','unknown')))
V=pd.read_csv(os.path.expanduser('~/out/val_block_travel.csv'),dtype={'pref':str,'sid':str}); C=pd.read_csv(os.path.expanduser('~/out/cv_block_travel.csv'),dtype={'pref':str})
V['res']=C.cv_mean.values-V.meas.values; V['reg']=V.pref.str.zfill(2).map(nl.REG)
V=V.merge(d[['sid','date','period']],on='sid',how='left')
for g in ('gen','mw'):
    D=V[V.grp==g]
    print(g); print(D.groupby('period').res.agg(['count','mean','std']).round(2).to_string())
    D=D[D.period!='unknown'].copy(); D['res_w']=D.res-D.groupby('reg').res.transform('mean')
    print(' within-block (block mean removed)'); print(D.groupby('period').res_w.agg(['count','mean']).round(2).to_string())
    a=D[D.period=='2021, during state of emergency'].res_w; b=D[D.period=='2021-22, not during state of emergency'].res_w
    if len(a)>10:
        diff=a.mean()-b.mean(); se=np.sqrt(a.var()/len(a)+b.var()/len(b)); print(' emergency minus other 2021 counts: %.2f dB (95%% CI %.2f to %.2f)'%(diff,diff-1.96*se,diff+1.96*se))
V.to_csv(os.path.expanduser('~/out/covid_check_points.csv'),index=False)
