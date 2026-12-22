"""Allocation of residents among the facades combined with receiver height: 4 m or the residential floors (194 cities).
Residents of a building are divided equally among its residential floors (1.5 + 3(k-1) m, levels interpolated in dB between the nine heights,
as in facade/compareX.py). On each floor, D places them at the most exposed receiver, D1 divides them equally among the noisier half of the
receivers of that floor, and D2 among all receivers by wall length; D1 and D2 apply to apartment buildings, other buildings keep D.
Input: ~/plateau/work (facade/shieldA.py, building maxima at nine heights), ~/plateau/workF (tilesF.py, per receiver, apartment buildings),
~/plateau/alloc, ~/thresholds/unit_curves.npz. Shares are valid at 55 dB and higher.
usage: allocation_floor.py <out dir> city1 city2 ..."""
import pandas as pd, numpy as np, glob, os, sys
from multiprocessing import Pool
from scipy.stats import spearmanr
H=os.path.expanduser('~/plateau'); HS=np.array([1.5,4.0,7.5,10.5,13.5,18.0,25.5,36.0,50.0]); HC=[f'h{j}' for j in range(9)]; ED=np.round(np.arange(55,80.05,0.1),1); V=['D_4m','D1_4m','D2_4m','D_floor','D1_floor','D2_floor']
def curve(L,w):
    o=np.argsort(L); Ls=L[o]; cw=np.cumsum(w[o][::-1])[::-1]; i=np.searchsorted(Ls,ED-1e-9); return np.where(i<len(Ls),cw[np.minimum(i,len(Ls)-1)],0.0) if len(L) else np.zeros(len(ED))
def floors(nf,f0):
    n=np.minimum(np.maximum(nf,1),60).astype(int); idx=np.repeat(np.arange(len(n)),n); k=np.concatenate([np.arange(a,a+m) for a,m in zip(f0.astype(int),n)]); z=np.clip(1.5+3*(k-1),HS[0],HS[-1])
    j=np.clip(np.searchsorted(HS,z)-1,0,len(HS)-2); return idx,k,j,(z-HS[j])/(HS[j+1]-HS[j]),n
def interp(M,idx,j,t): a,b=M[idx,j],M[idx,j+1]; return np.where(t<=0,a,np.where(t>=1,b,a*(1-t)+np.nan_to_num(b)*t))
def one(c):
    B=pd.read_parquet(f'{H}/alloc/{c}_bldgA.parquet',columns=['gid','usage','nf','f0','pop','rec','KEY_CODE']); B=B[(B.rec==1)&(B['pop']>0)].reset_index(drop=True); B['nf']=B.nf.clip(lower=1); B['muni']=B.KEY_CODE.astype(str).str[:5]
    u=B.usage.astype(str).str.strip().str.replace('.0','',regex=False); B['apt']=(u.isin(['412','414'])|(B.nf>=4)).values
    F=pd.concat([pd.read_parquet(f,columns=['gid']+[f'max1_h{j}' for j in range(9)]) for f in glob.glob(f'{H}/work/{c}/tiles/*_fac.parquet')],ignore_index=True).drop_duplicates('gid')
    M=B[['gid']].merge(F,on='gid',how='left').iloc[:,1:].fillna(40.0).to_numpy(float); pop=B['pop'].values.astype(float); apt=B.apt.values; MUN=np.array(sorted(B.muni.unique())); mu=np.searchsorted(MUN,B.muni.values).astype(np.int16); B['mc']=mu
    out={v:[] for v in V}; add=lambda v,L,w,m: (lambda k: out[v].append((L[k],w[k],m[k])))(np.asarray(L)>=54.5)   # (level, residents, municipality index)
    idx,k,j,t,n=floors(B.nf.values,B.f0.values); Lf=interp(M,idx,j,t); wf=pop[idx]/n[idx]; oth=~apt
    add('D_4m',M[:,1],pop,mu); add('D_floor',Lf,wf,mu[idx])
    for v in ('D1','D2'): add(v+'_4m',M[oth,1],pop[oth],mu[oth]); add(v+'_floor',Lf[oth[idx]],wf[oth[idx]],mu[idx][oth[idx]])
    fs=glob.glob(f'{H}/workF/{c}/t_*_rec.parquet'); chk=0.0
    if fs:
        parts=[]; gids=0
        for f in fs:   # a building lies in one tile; receivers below 54.5 dB at every height never reach 55 dB
            r=pd.read_parquet(f); g=r.groupby('gid',sort=False)['len']; r['n']=g.transform('size').astype('int32'); r['tl']=g.transform('sum'); gids+=r.gid.nunique(); parts.append(r[r[HC].max(axis=1)>=54.5])
        assert abs(gids-apt.sum())<=0.01*apt.sum()+1,(c,gids,apt.sum())
        R=pd.concat(parts,ignore_index=True).merge(B[['gid','nf','f0','pop','mc']],on='gid',how='inner'); del parts
        if len(R):
            m4=R.groupby('gid').h1.max(); s=pd.Series(M[:,1],index=B.gid).loc[m4.index]; q=m4>=54.5; chk=float((m4-s)[q].abs().max()) if q.any() else 0.0   # same maxima as shieldA.py
            A=R[HC].to_numpy(float); w=R['pop'].values.astype(float); half=np.maximum(np.floor(R.n.values/2),1); sl=(R['len']/R.tl).values; mr=R.mc.values; gc=pd.factorize(R.gid)[0]
            def alloc(L,gg,w,half,sl,m,tag):
                o=np.lexsort((-L,gg)); G=gg[o]; st=np.r_[True,G[1:]!=G[:-1]]; pos=np.arange(len(G)); rk=pos-np.maximum.accumulate(np.where(st,pos,0))+1; ok=rk<=half[o]
                add('D1_'+tag,L[o][ok],(w/half)[o][ok],m[o][ok]); add('D2_'+tag,L,w*sl,m)
            alloc(A[:,1],gc,w,half,sl,mr,'4m')
            ix,kk,jj,tt,nn=floors(R.nf.values,R.f0.values); alloc(interp(A,ix,jj,tt),gc[ix].astype(np.int64)*200+kk,w[ix]/nn[ix],half[ix],sl[ix],mr[ix],'floor')
    cur=[];rows=[]
    for v in V:
        L=np.concatenate([x[0] for x in out[v]]); w=np.concatenate([x[1] for x in out[v]]); m=np.concatenate([x[2] for x in out[v]]); cur.append(curve(L,w))
        d=pd.DataFrame({'muni':MUN,**{f'n{T}':np.bincount(m,weights=w*(L>=T),minlength=len(MUN)) for T in (55,60,65)}}); d['variant']=v; d['city']=c; rows.append(d)
    U=pd.concat(rows); U['pop']=U.muni.map(B.groupby('muni')['pop'].sum()); return c,np.array(cur),pop.sum(),U,chk
if __name__=='__main__':
    OUT=sys.argv[1]; CIT=sorted(sys.argv[2:],key=lambda c:-os.path.getsize(f'{H}/alloc/{c}_bldgA.parquet')); os.makedirs(OUT,exist_ok=True)
    res=[one(c) for c in CIT[:1]]   # the largest city alone (memory)
    with Pool(3,maxtasksperchild=4) as p:
        for r in p.imap_unordered(one,CIT[1:],chunksize=1): res.append(r); print(len(res),r[0],flush=True)
    print('cities',len(res),'largest difference of building maxima at 4 m (dB)',max(r[4] for r in res)); U=pd.concat([r[3] for r in res]); U.to_csv(f'{OUT}/unit_alloc_floor.csv',index=False)
    np.savez_compressed(f'{OUT}/alloc_floor_curves.npz',city=np.array([r[0] for r in res]),variants=np.array(V),ED=ED,acc=np.array([r[1] for r in res]),tot=np.array([r[2] for r in res]))
    Z=np.load(os.path.expanduser('~/thresholds/unit_curves.npz')); iA=list(Z['variants']).index('A'); ZE=Z['ED']; i0=int(np.argmin(abs(ZE-55))); sl=slice(i0,i0+len(ED)); assert np.allclose(ZE[sl],ED)
    S=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str}); cl=S.groupby('city').cls.first(); cs=[r[0] for r in res]
    G={'194 cities':cs,'Tokyo 23 wards and Osaka':['tokyo23','osaka'],'Without Tokyo 23 wards and Osaka':[c for c in cs if c not in('tokyo23','osaka')],'Wards':[c for c in cs if cl.get(c)=='ward'],'Cities of 200,000 or more':[c for c in cs if cl.get(c)=='city200k'],'50,000-200,000':[c for c in cs if cl.get(c)=='city50k'],'Fewer than 50,000':[c for c in cs if cl.get(c)=='small']}
    rows=[]
    for k,C in G.items():
        x=[r for r in res if r[0] in C]; 
        if not x: continue
        P=sum(r[2] for r in x); m=np.isin(Z['city'],C); a=Z['acc'][m,iA][:,sl].sum(0)/Z['tot'][m,iA].sum()
        for i,v in enumerate(V):
            d=sum(r[1][i] for r in x)/P; s=a-d; cr=np.nan
            for q in range(1,151):
                if s[q-1]>0 and s[q]<=0: t=s[q-1]/(s[q-1]-s[q]); cr=ED[q-1]+.1*t; ref=(a[q-1]+t*(a[q]-a[q-1]))<.005; break
            rows.append({'set':k,'pop_M':P/1e6,'variant':v,**{f'p{T}':d[(T-55)*10]*100 for T in (55,60,65)},'cross_A':cr,'reference':bool(cr==cr and ref)})
    T=pd.DataFrame(rows); T.to_csv(f'{OUT}/alloc_floor_summary.csv',index=False); print(T.round(3).to_string())
    U0=S[S.main&(S.upop>=1000)].set_index('muni'); ui={x:i for i,x in enumerate(Z['units'])}
    if set(U0.index)<=set(U.muni):
        se=np.array([ui[x] for x in U0.index]); up=U0.upop.values; order=lambda x: np.lexsort((-up,-x)); rr=[]
        for t in (55,60,65):
            a=(Z['acc'][se,iA]/Z['tot'][se,iA][:,None])[:,int(np.argmin(abs(ZE-t)))]; oa=order(a)
            for v in V:
                x=U[U.variant==v].set_index('muni'); f=(x[f'n{t}']/x['pop']).reindex(U0.index).values; top=set(order(f)[:64]); rr.append({'threshold':t,'variant':v,'rho_A':spearmanr(a,f)[0],**{f'cap{q}':len(top&set(oa[:int(round(q/100*len(se)))])) for q in (20,30,40)}})
        R=pd.DataFrame(rr); R.to_csv(f'{OUT}/alloc_floor_ranking.csv',index=False); print(R.round(3).to_string())
