"""Exposed residents of facade allocations D, D1, D2 by small area (4 m, with shielding), and the share contained in small areas
chosen by the national model. Allocation definitions as in allocation.py (D1_apt, D2_apt)."""
import pandas as pd, numpy as np, glob, os
from multiprocessing import Pool
H=os.path.expanduser('~/plateau'); OUT=os.environ.get('SCREEN',os.path.expanduser('~/screening')).rstrip('/')+'/smallarea_alloc.parquet'
U=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str}); main=sorted(set(U[U.main].city))
def one(c):
    R=pd.concat([pd.read_parquet(f) for f in glob.glob(f'{H}/workD/{c}/tiles/*_rec.parquet')],ignore_index=True)
    B=pd.read_parquet(f'{H}/alloc/{c}_bldgA.parquet',columns=['gid','usage','nf','pop','rec','KEY_CODE']); B=B[(B.rec==1)&(B['pop']>0)]
    u=B.usage.astype(str).str.strip().str.replace('.0','',regex=False); B=B.assign(apt=(u.isin(['412','414'])|(B.nf.fillna(1)>=4)).values)
    R=R.merge(B[['gid','pop','apt','KEY_CODE']],on='gid').sort_values(['gid','L1'],ascending=[True,False]); g=R.groupby('gid',sort=False)
    n=g.L1.transform('size'); k=np.maximum(np.floor(n/2),1); rk=g.cumcount()+1; P=R['pop']; a=R.apt.values
    wm=np.where(rk==1,P,0.); W={'D':wm,'D1':np.where(a,np.where(rk<=k,P/k,0.),wm),'D2':np.where(a,P*R['len']/g['len'].transform('sum'),wm)}
    d=pd.DataFrame({'KEY_CODE':R.KEY_CODE.astype(str),**{f'{v}_{t}':W[v]*(R.L1>=t).values for v in W for t in (55,60,65)}}).groupby('KEY_CODE').sum()
    b=B.groupby(B.KEY_CODE.astype(str)).agg(bpop=('pop','sum'),nb=('gid','size')); d=b.join(d).fillna(0); d['city']=c; return d.reset_index()
if __name__=='__main__':
    if not os.path.exists(OUT):
        r=[one('tokyo23')]
        with Pool(3) as p: r+=p.map(one,[c for c in main if c!='tokyo23'],chunksize=1)
        pd.concat(r).to_parquet(OUT)
    X=pd.read_parquet(OUT); S=pd.read_csv(f'{H}/cmpAll/smallarea_values.csv',dtype={'KEY_CODE':str,'city':str}); S=S[S.city.isin(main)&(S.variant=='national')].drop(columns='variant')
    A=pd.read_csv(glob.glob(f'{H}/alloc/*_smallareas.csv')[0],nrows=2); print(A.columns.tolist())
    X=S.merge(X,on=['city','KEY_CODE'],how='left').fillna(0); p=X['pop'].values; print(len(X),p.sum(),X.bpop.sum(),{c:round(X[c].sum()/X.bpop.sum()*100,2) for c in X if c[0]=='D' and '_' in c}, {t:round((X[f'p{t}']*p).sum()/p.sum()*100,2) for t in (55,60,65)})
    rows=[]
    def add(t,v,rule,key,q,by):
        k=np.lexsort((-p,-key)); w=(p if by=='pop' else X.nb.values if by=='bld' else np.ones(len(X)))[k]; m=np.cumsum(w)/w.sum()<=q; e=X[f'{v}_{t}'].values[k]
        return dict(threshold=t,alloc=v,rule=rule,basis=by,q=q,areas=100*m.mean(),pop=100*p[k][m].sum()/p.sum(),bld=100*X.nb.values[k][m].sum()/X.nb.sum(),exposed=100*e[m].sum()/e.sum())
    for t in (55,60,65):
        a=X[f'p{t}'].values
        for v in ('D','D1','D2'):
            e=X[f'{v}_{t}'].values; s=np.divide(e,X.bpop.values,out=np.zeros(len(X)),where=X.bpop.values>0)
            for q in (.1,.2,.3):
                rows+= [add(t,v,'A share',a,q,'pop'),add(t,v,'ideal share',s,q,'pop'),add(t,v,'A number',a*p,q,'n'),add(t,v,'ideal number',e,q,'n'),add(t,v,'population',p.astype(float),q,'n')]
    T=pd.DataFrame(rows); T.to_csv(OUT.replace('smallarea_alloc.parquet','smallarea_capture.csv'),index=False); pd.set_option('display.width',200)
    print(T.pivot_table(index=['threshold','alloc'],columns=['rule','q'],values='exposed').round(1).to_string()); Q=T[(T.alloc=='D')&T.rule.str.startswith('A')]; print(Q.round(1).to_string())
