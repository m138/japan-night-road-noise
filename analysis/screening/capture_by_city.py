"""Capture by city (selection within each city) and cluster bootstrap over cities."""
from screen_lib import *
Q=.3; t=60; rows=[]; names=['national model, share','population density','road density','traffic density','national model, number per building','population per building']
for c,g in D.groupby('city'):
    if len(g)<20: continue
    g=g.reset_index(drop=True); K=keys(g,t)
    r=dict(city=c,areas=len(g),pop=g['pop'].sum(),D_exposed=g.D_60.sum(),share=100*g.D_60.sum()/g.bpop.sum())
    for a in AL:
        for n in names:
            o=order(g,K[n])
            for cost in ('pop','nb'): r[f'{a}|{n}|{cost}']=curve(g,o,cost,f'{a}_60',[Q])[0] if g[f'{a}_60'].sum()>0 else np.nan
    rows.append(r)
C=pd.DataFrame(rows); C.to_csv(O+'capture_by_city.csv',index=False)
for mn in (100,500):
    V=C[C.D_exposed>=mn]; print('cities with at least',mn,'exposed residents (D):',len(V))
    for cost in ('pop','nb'):
        for a in AL:
            print(cost,a,{n:'%.0f (%.0f-%.0f)'%tuple(V[f'{a}|{n}|{cost}'].quantile([.5,.25,.75])) for n in names},
              'nat>dens %d nat>traffic %d; diff traffic median %.1f IQR %.1f %.1f'%((V[f'{a}|{names[0]}|{cost}']>V[f'{a}|{names[1]}|{cost}']).sum(),(V[f'{a}|{names[0]}|{cost}']>V[f'{a}|{names[3]}|{cost}']).sum(),*(V[f'{a}|{names[0]}|{cost}']-V[f'{a}|{names[3]}|{cost}']).quantile([.5,.25,.75])))
V=C[C.D_exposed>=100]; print('by size'); V=V.assign(cl=pd.cut(V['pop'],[0,1e5,2e5,5e5,1e8],labels=['<100k','100-200k','200-500k','500k+']))
print(V.groupby('cl',observed=True)[[f'D|{names[i]}|pop' for i in (0,1,3)]].agg(['median','size']).round(0).to_string())
print(V.sort_values(f'D|{names[0]}|pop')[['city','pop','areas','D_exposed','share']+[f'D|{names[i]}|pop' for i in (0,1,3)]].head(8).round(1).to_string())
# pooled selection: contribution by city and bootstrap over cities (national ranking redone in every resample)
rng=np.random.default_rng(1); G=[g.index.values for _,g in D.groupby('city')]; K=keys(D,t); NM=['national model, share','population density','traffic density']
Mg=M.groupby('city').indices; MG=[Mg.get(c,np.array([],int)) for c in D.groupby('city').groups]; KM=keys(M,t)
def stat(ix,im):
    out=[]
    for F,KK,i in ((D,K,ix),(M,KM,im)):
        F2=F.iloc[i]
        for n in NM:
            o=np.lexsort((-F2['pop'].values,-KK[n][i]))
            for a in AL: out+= [curve(F2,o,'pop',f'{a}_60',[.3])[0],curve(F2,o,'nb',f'{a}_60',[.3])[0]]
    return out
Z=[]
for b in range(500):
    j=rng.integers(0,len(G),len(G)); Z.append(stat(np.concatenate([G[x] for x in j]),np.concatenate([MG[x] for x in j])))
Z=np.array(Z).reshape(500,2,3,3,2); P=np.array(stat(np.arange(len(D)),np.arange(len(M)))).reshape(2,3,3,2); np.save(O+'boot.npy',Z)
def ci(z,p): return '%.1f (%.1f-%.1f)'%(p,*np.percentile(z,[2.5,97.5]))
for ci_,cost in enumerate(('pop','nb')):
    for ai,a in enumerate(AL):
        z=Z[...,ai,ci_]; p=P[...,ai,ci_]
        print(cost,a,'small nat',ci(z[:,0,0],p[0,0]),'small nat-dens',ci(z[:,0,0]-z[:,0,1],p[0,0]-p[0,1]),'small nat-traf',ci(z[:,0,0]-z[:,0,2],p[0,0]-p[0,2]),'| muni nat-dens',ci(z[:,1,0]-z[:,1,1],p[1,0]-p[1,1]),'muni nat-traf',ci(z[:,1,0]-z[:,1,2],p[1,0]-p[1,2]),'| unit: nat',ci(z[:,0,0]-z[:,1,0],p[0,0]-p[1,0]),'dens',ci(z[:,0,1]-z[:,1,1],p[0,1]-p[1,1]),'traf',ci(z[:,0,2]-z[:,1,2],p[0,2]-p[1,2]),'| small traf - muni nat',ci(z[:,0,2]-z[:,1,0],p[0,2]-p[1,0]))
