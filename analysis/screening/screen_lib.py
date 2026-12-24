"""Shared inputs and selection functions of the screening analysis (selection of areas for detailed assessment).
D: census small areas of the 194 cities; M: the 320 municipalities with at least 1,000 residents.
Inputs in $SCREEN (default ~/screening): smallarea_alloc.parquet (smallarea_alloc.py), smallarea_indicators.parquet (smallarea_indicators.py),
smallarea_receptors.parquet (facade_receivers.py); and ~/plateau/cmpAll/smallarea_values.csv, ~/results/plateauX/unit_values.csv.
Outputs of the scripts that import this module are written to $SCREEN."""
import pandas as pd, numpy as np, os
H=os.path.expanduser('~'); O=os.environ.get('SCREEN',f'{H}/screening').rstrip('/')+'/'; B=O; AL=('D','D1','D2'); T=(55,60,65)
X=pd.read_parquet(B+'smallarea_alloc.parquet').drop(columns='city'); I=pd.read_parquet(B+'smallarea_indicators.parquet')
S=pd.read_csv(f'{H}/plateau/cmpAll/smallarea_values.csv',dtype={'KEY_CODE':str,'city':str}); U=pd.read_csv(f'{H}/results/plateauX/unit_values.csv',dtype={'city':str,'muni':str}); main=set(U[U.main].city)
S=S[S.city.isin(main)&(S.variant=='national')]; D=S.merge(X,on='KEY_CODE',how='left').merge(I,on='KEY_CODE',how='left').fillna(0); D['muni']=D.KEY_CODE.str[:5]; D=D[D.km2>0].reset_index(drop=True)
for t in T: D[f'A_{t}']=D[f'p{t}']*D['pop']
if os.path.exists(O+'smallarea_receptors.parquet'): D=D.merge(pd.read_parquet(O+'smallarea_receptors.parquet').groupby('KEY_CODE',as_index=False).nrec.sum(),on='KEY_CODE',how='left').fillna({'nrec':0})
add=['pop','bpop','nb','km2','len','vkm']+(['nrec'] if 'nrec' in D else [])+[f'A_{t}' for t in T]+[f'{a}_{t}' for a in AL for t in T]
big=set(U[U.main&(U.upop>=1000)].muni); M=D[D.muni.isin(big)].groupby(['muni','city'],as_index=False)[add].sum()
def div(a,b): return np.divide(a,b,out=np.full(len(a),-1.),where=np.asarray(b)>0)
def keys(F,t):
    p=F['pop'].values.astype(float); k2=F.km2.values; nb=F.nb.values; A=F[f'A_{t}'].values
    return {'national model, share':A/p,'population density':p/k2,'road density':F.len.values/k2,'traffic density':F.vkm.values/k2,
            'national model, number':A,'population':p,'traffic density x population':F.vkm.values/k2*p,
            'national model, number per building':div(A,nb),'population per building':div(p,nb),'traffic density x population per building':div(F.vkm.values/k2*p,nb)}
def order(F,k): return np.lexsort((-F['pop'].values,-np.asarray(k,float)))
def curve(F,o,cost,e,q):
    """Captured share (%) of e when areas are added in order o until a share q of cost; linear within the last area."""
    c=np.r_[0,np.cumsum(F[cost].values[o])]; y=np.r_[0,np.cumsum(F[e].values[o])]; return 100*np.interp(np.asarray(q)*c[-1],c,y)/y[-1]
