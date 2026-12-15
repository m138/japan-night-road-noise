"""Unit-level threshold curves for the stepwise comparison.
For every unit (municipality or ward) of the 194 main cities: weight at or above each Lnight threshold (40-80 dB, 0.1 dB) for
  A national, B point sources at the national receptors, B2 building centroid, C most exposed facade without screening,
  D with screening (4 m), F with screening at the height of each residential floor (as compareX.py).
Small areas without any building keep the national receptors (value A) in B2, C, D and F.
usage: unit_curves.py <decomp dir> <out npz>"""
import pandas as pd, numpy as np, sys, os, glob
DD,OUT=sys.argv[1:3]; H=os.path.expanduser('~/plateau')
RS=pd.read_csv(os.path.expanduser('~/results/plateauX/city_res_share.csv'),dtype={'city':str}); main=set(RS.city[RS.main])
L=lambda x: np.clip(np.nan_to_num(np.asarray(x,dtype=float),nan=40.0),40,None)
ED=np.round(np.arange(40,80.01,0.1),1); VV=['A','B','B2','C','D','F']
HS=np.array([1.5,4.0,7.5,10.5,13.5,18.0,25.5,36.0,50.0])
def curve(Lv,w):
    i=np.clip(np.floor((Lv-40)*10+1e-6).astype(int),0,len(ED)-1); h=np.bincount(i,weights=w,minlength=len(ED)); return np.cumsum(h[::-1])[::-1]
acc={}; tot={}; ucity={}
for f in sorted(glob.glob(f'{DD}/*_bld.parquet')):
    city=os.path.basename(f)[:-len('_bld.parquet')]
    if city not in main: continue
    R=pd.read_parquet(f'{DD}/{city}_rec.parquet'); B=pd.read_parquet(f); Rn=R[R.kind=='none']
    F=pd.concat([pd.read_parquet(x,columns=['gid']+[f'max1_h{j}' for j in range(9)]) for x in glob.glob(f'{H}/work/{city}/tiles/*_fac.parquet')],ignore_index=True).drop_duplicates('gid')
    F.columns=['gid']+[f'fh{j}' for j in range(9)]; B=B.merge(F,on='gid',how='left')
    M1=B[[f'fh{j}' for j in range(9)]].fillna(40.0).to_numpy()
    nf=B.nf.clip(lower=1).astype(int).values; f0=B.f0.astype(int).values; nfc=np.minimum(nf,60)
    idx=np.repeat(np.arange(len(B)),nfc); k=np.concatenate([np.arange(a,a+n) for a,n in zip(f0,nfc)]); z=np.clip(1.5+3*(k-1),HS[0],HS[-1])
    jj=np.clip(np.searchsorted(HS,z)-1,0,len(HS)-2); t=(z-HS[jj])/(HS[jj+1]-HS[jj]); Lf=M1[idx,jj]*(1-t)+M1[idx,jj+1]*t
    mb=B.KEY_CODE.str[:5].values; mn=Rn.KEY_CODE.str[:5].values
    V={'A':(L(R.LA),R.w.values,R.KEY_CODE.str[:5].values),'B':(L(R.LB),R.w.values,R.KEY_CODE.str[:5].values)}
    for v,col in (('B2','LB2'),('C','max0_h1'),('D','max1_h1')): V[v]=(np.r_[L(B[col]),L(Rn.LA)],np.r_[B['pop'].values,Rn.w.values],np.r_[mb,mn])
    V['F']=(np.r_[L(Lf),L(Rn.LA)],np.r_[B['pop'].values[idx]/nfc[idx],Rn.w.values],np.r_[mb[idx],mn])
    for v,(Lv,w,mu) in V.items():
        for m in np.unique(mu):
            kk=mu==m; acc[(m,v)]=acc.get((m,v),0)+curve(Lv[kk],w[kk]); tot[(m,v)]=tot.get((m,v),0)+w[kk].sum(); ucity.setdefault(m,city)
    print(city,len(B),flush=True)
units=sorted({m for m,_ in acc})
CV=np.array([[acc.get((m,v),np.zeros(len(ED))) for v in VV] for m in units]); TT=np.array([[tot.get((m,v),0.0) for v in VV] for m in units])
np.savez_compressed(OUT,units=np.array(units),city=np.array([ucity[m] for m in units]),variants=np.array(VV),ED=ED,acc=CV,tot=TT)
print('units',len(units))
