"""Threshold curves of the allocation variants by city, saved for reuse.
Same calculation as allocation.py (D, D1, D2, D1_apt, D2_apt at 4 m with shielding); the output keeps the number of
residents at or above each threshold (40-80 dB, 0.1 dB steps) for every city, so that crossovers can be recalculated
against any version of the national model without reading the receivers again.
usage: alloc_curves.py <out npz> [workers]"""
import pandas as pd, numpy as np, glob, os, sys
from multiprocessing import Pool
H=os.path.expanduser('~/plateau'); ED=np.round(np.arange(40,80.05,0.1),1); V=['D','D1','D2','D1_apt','D2_apt']
def curve(L,w):
    o=np.argsort(L); Ls=L[o]; cw=np.cumsum(w[o][::-1])[::-1]; i=np.searchsorted(Ls,ED-1e-9); return np.where(i<len(Ls),cw[np.minimum(i,len(Ls)-1)],0.0)
def one(c):
    R=pd.concat([pd.read_parquet(f) for f in glob.glob(f'{H}/workD/{c}/tiles/*_rec.parquet')],ignore_index=True)
    B=pd.read_parquet(f'{H}/alloc/{c}_bldgA.parquet',columns=['gid','usage','nf','pop','rec','KEY_CODE']); B=B[(B.rec==1)&(B['pop']>0)]
    u=B.usage.astype(str).str.strip().str.replace('.0','',regex=False); apt=u.isin(['412','414'])|(B.nf.fillna(1)>=4); B=B.assign(apt=apt.values)
    R=R.merge(B[['gid','pop','apt','KEY_CODE']],on='gid',how='inner')
    R=R.sort_values(['gid','L1'],ascending=[True,False]); g=R.groupby('gid',sort=False)
    n=g.L1.transform('size'); k=np.maximum(np.floor(n/2),1); rk=g.cumcount()+1
    w_max=np.where(rk==1,R['pop'],0.0); w_half=np.where(rk<=k,R['pop']/k,0.0); w_len=R['pop']*R['len']/g['len'].transform('sum')
    a=R.apt.values
    W={'D':w_max,'D1':w_half,'D2':w_len,'D1_apt':np.where(a,w_half,w_max),'D2_apt':np.where(a,w_len,w_max)}
    L=R.L1.values.astype(float)
    return c,np.array([curve(L,np.asarray(W[v],float)) for v in V]),float(B['pop'].sum()),float(B['pop'][B.apt].sum()),float(R['pop'][rk==1].sum())
if __name__=='__main__':
    OUT=sys.argv[1]; nw=int(sys.argv[2]) if len(sys.argv)>2 else 3
    cities=sorted(os.listdir(f'{H}/workD'),key=lambda c:-sum(os.path.getsize(f) for f in glob.glob(f'{H}/workD/{c}/tiles/*_rec.parquet')))
    res=[]
    with Pool(nw,maxtasksperchild=8) as p:
        for i,r in enumerate(p.imap_unordered(one,cities,chunksize=1)):
            res.append(r)
            if i%20==0: print(i,r[0],flush=True)
    res.sort(key=lambda r:r[0])
    np.savez_compressed(OUT,city=np.array([r[0] for r in res]),variants=np.array(V),ED=ED,acc=np.array([r[1] for r in res]),tot=np.array([r[2] for r in res]),
                        apt_pop=np.array([r[3] for r in res]),pop_with_receivers=np.array([r[4] for r in res]))
    print('cities',len(res),'residents (millions)',sum(r[2] for r in res)/1e6,'in apartment buildings',sum(r[3] for r in res)/1e6,'with receivers',sum(r[4] for r in res)/1e6)
