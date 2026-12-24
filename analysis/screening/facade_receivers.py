"""Per small area: number of facade receptors (computing load). Per building with a facade level of 60 dB or more: residents and position."""
import pandas as pd, numpy as np, glob, os
from multiprocessing import Pool
H=os.path.expanduser('~/plateau'); O=os.environ.get('SCREEN',os.path.expanduser('~/screening')).rstrip('/')+'/'
U=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str}); main=sorted(set(U[U.main].city))
def one(c):
    R=pd.concat([pd.read_parquet(f,columns=['gid','L1']) for f in glob.glob(f'{H}/workD/{c}/tiles/*_rec.parquet')],ignore_index=True)
    g=R.groupby('gid').L1.agg(['size','max'])
    B=pd.read_parquet(f'{H}/alloc/{c}_bldgA.parquet',columns=['gid','usage','nf','pop','rec','KEY_CODE','lon','lat']); B=B[(B.rec==1)&(B['pop']>0)].merge(g,left_on='gid',right_index=True,how='left')
    B['KEY_CODE']=B.KEY_CODE.astype(str); u=B.usage.astype(str).str.strip().str.replace('.0','',regex=False); B['apt']=(u.isin(['412','414'])|(B.nf.fillna(1)>=4)).values
    n=B.groupby('KEY_CODE')['size'].sum().rename('nrec').reset_index(); E=B.loc[B['max']>=60,['KEY_CODE','pop','lon','lat','max','apt']].assign(city=c)
    return n,E
if __name__=='__main__':
    with Pool(4) as p: r=p.map(one,['tokyo23']+[c for c in main if c!='tokyo23'],chunksize=1)
    pd.concat([a for a,_ in r]).to_parquet(O+'smallarea_receptors.parquet'); E=pd.concat([b for _,b in r]); E.to_parquet(O+'exposed_buildings.parquet'); print(len(E),E['pop'].sum())
