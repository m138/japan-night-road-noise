import os
import pandas as pd, numpy as np, glob
exec(open('cand_load.py').read().split("rows=[]")[0])
rows=[]
for f in sorted(glob.glob(os.path.expanduser('~/stepwise/decomp/*_bld.parquet'))):
    d=pd.read_parquet(f,columns=['KEY_CODE','pop','rec','nf','area'])
    d['muni']=d.KEY_CODE.str[:5]; d['per']=4*np.sqrt(d.area.clip(lower=0))
    d['nfc']=d.nf.fillna(1).clip(1,None)
    d['load']=d.per*np.minimum(d.nfc,9)  # facade perimeter x height levels (<=9)
    rows.append(d.groupby('muni').agg(bld=('pop','size'),rec=('rec','sum'),recmax=('rec','max'),load=('load','sum'),pop=('pop','sum')))
G=pd.concat(rows).groupby(level=0).agg({'bld':'sum','rec':'sum','recmax':'max','load':'sum','pop':'sum'})
G=G[G.index.isin(U.index)]; G['cand']=G.index.isin(cand)
print('rec max',G.recmax.max())
tot=G[['bld','load','pop']].sum(); c=G[G.cand][['bld','load','pop']].sum(); print((c/tot).round(3))
