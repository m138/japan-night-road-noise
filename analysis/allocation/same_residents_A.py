"""National model (A) restricted to the residents of the allocation analysis.
The allocation analysis (allocation.py) covers the residents allocated to residential buildings (50.7 million in the 194 cities).
The main comparison (comparison/thresholds/unit_curves.py) also keeps the national receivers of small areas without any building
(kind == 'none' in the receiver tables of comparison/decomp.py). Here the curves of A are rebuilt per unit (municipality or ward)
from the national receivers with kind != 'none', with the same binning as unit_curves.py, so that A and the allocation variants
refer to the same residents. Output: curves for all residents (A_all) and for the residents on buildings (A_bld).
usage: same_residents_A.py <decomp dir> <out npz>     (decomp dir: ~/stepwise/decomp)"""
import pandas as pd, numpy as np, sys, os, glob
DD,OUT=sys.argv[1:3]
RS=pd.read_csv(os.path.expanduser('~/results/plateauX/city_res_share.csv'),dtype={'city':str}); main=set(RS.city[RS.main])
L=lambda x: np.clip(np.nan_to_num(np.asarray(x,dtype=float),nan=40.0),40,None)
ED=np.round(np.arange(40,80.01,0.1),1)
def curve(Lv,w):
    i=np.clip(np.floor((Lv-40)*10+1e-6).astype(int),0,len(ED)-1); h=np.bincount(i,weights=w,minlength=len(ED)); return np.cumsum(h[::-1])[::-1]
acc={}; tot={}; ucity={}; kinds={}; bpop={}
for f in sorted(glob.glob(f'{DD}/*_rec.parquet')):
    city=os.path.basename(f)[:-len('_rec.parquet')]
    if city not in main: continue
    R=pd.read_parquet(f,columns=['KEY_CODE','w','LA','kind'])
    for k,v in R.groupby('kind').w.sum().items(): kinds[k]=kinds.get(k,0)+float(v)
    bpop[city]=float(pd.read_parquet(f'{DD}/{city}_bld.parquet',columns=['pop'])['pop'].sum())
    mu=R.KEY_CODE.str[:5].values; La=L(R.LA); w=R.w.values.astype(float); keep=(R.kind!='none').values
    for m in np.unique(mu):
        for name,kk in (('all',mu==m),('bld',(mu==m)&keep)):
            acc[(m,name)]=acc.get((m,name),0)+curve(La[kk],w[kk]); tot[(m,name)]=tot.get((m,name),0)+w[kk].sum()
        ucity.setdefault(m,city)
units=sorted({m for m,_ in acc})
CV=np.array([[acc[(m,v)] for v in ('all','bld')] for m in units]); TT=np.array([[tot[(m,v)] for v in ('all','bld')] for m in units])
np.savez_compressed(OUT,units=np.array(units),city=np.array([ucity[m] for m in units]),variants=np.array(['A_all','A_bld']),ED=ED,acc=CV,tot=TT)
print('units',len(units),'cities',len(set(ucity.values())))
print('receiver weight by kind (millions):',{k:round(v/1e6,4) for k,v in kinds.items()})
print('population on buildings (decomp _bld), millions:',round(sum(bpop.values())/1e6,4))
print('A all, A bld totals (millions):',TT.sum(0)/1e6)
ti=lambda t:int(np.argmin(np.abs(ED-t)))
for t in (55,60,65): print(t,'A all %.4f  A bld %.4f'%tuple(CV[:,j,ti(t)].sum()/TT[:,j].sum()*100 for j in (0,1)))
