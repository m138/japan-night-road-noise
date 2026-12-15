import os
import pandas as pd, numpy as np, sys
sys.path.insert(0,os.path.expanduser('~/noise_lib')); import noise_lib as nl
R=pd.read_csv('res/val_allroads.csv',dtype={'pref':str,'point':str,'jis':str,'year':str}); R['pref']=R.pref.str.zfill(2)
V=pd.read_csv(os.path.expanduser('~/out/val_block_travel.csv'),dtype={'pref':str,'point':str,'jis':str,'year':str}); V['pref']=V.pref.str.zfill(2)
R['reg']=R.pref.map(nl.REG); R['own']=np.where(R.grp=='gen',R.reg,R.gk_own)
print('single reproduces est:',np.allclose(np.sort(10*np.log10(R.E_single)),np.sort(V.est),atol=1e-6))
for c in ['single','route','all']: R[f'L_{c}']=10*np.log10(R[f'E_{c}'])
R['d_route']=R.L_route-R.L_single; R['d_all']=R.L_all-R.L_single
print(R.groupby('grp')[['d_route','d_all']].describe(percentiles=[.5,.9]).round(2).T)
print('share of points where other roads add >=1 dB:',R.groupby('grp').apply(lambda x:(x.d_all>=1).mean()).round(3).to_dict(), ' >=3 dB:',R.groupby('grp').apply(lambda x:(x.d_all>=3).mean()).round(3).to_dict())
GK=['gen','mw1','mw2','mwother']
def keys(D): return np.where(D.grp=='gen',D.reg,D.gk_own)
def predict(D,bg,bm,mode):
    if mode!='all':
        b=np.where(D.grp=='gen',D.reg.map(bg),D.gk_own.map(bm)); return D[f'L_{mode}']-b
    E=D.E_gen*10**(-D.reg.map(bg)/10)
    for g in GK[1:]: E=E+D[f'E_{g}']*10**(-bm.get(g,np.mean(list(bm.values())))/10)
    return 10*np.log10(E)
def fit(T,mode,it=30):
    if mode!='all':
        e=T[f'L_{mode}']-T.meas; return e[T.grp=='gen'].groupby(T.reg).mean().to_dict(), e[T.grp=='mw'].groupby(T.gk_own).mean().to_dict()
    bg={r:0.0 for r in T.reg.unique()}; bm={g:0.0 for g in GK[1:]}
    for _ in range(it):   # joint fixed point: mean error zero in every group
        e=predict(T,bg,bm,'all')-T.meas
        for r,v in e[T.grp=='gen'].groupby(T.reg).mean().items(): bg[r]+=v
        for g,v in e[T.grp=='mw'].groupby(T.gk_own).mean().items(): bm[g]+=v
    return bg,bm
rows=[]; fits={}
for mode in ['single','route','all']:
    bg,bm=fit(R,mode); fits[mode]=(bg,bm)
    raw=R[f'L_{mode}']-R.meas
    cv=pd.Series(np.nan,index=R.index)
    for p in R.pref.unique():
        tr=R[R.pref!=p]; te=R.pref==p; a,b=fit(tr,mode,it=15)
        for r in R.reg.unique(): a.setdefault(r,np.mean(list(a.values())))
        cv[te]=predict(R[te],a,b,mode)
    for g in ['gen','mw']:
        m=R.grp==g; e=(cv-R.meas)[m]
        rows.append({'mode':mode,'grp':g,'n':int(m.sum()),'raw_bias':raw[m].mean(),'raw_sd':raw[m].std(),'raw_r':np.corrcoef(R[f'L_{mode}'][m],R.meas[m])[0,1],
                     'cv_bias':e.mean(),'cv_sd':e.std(),'cv_rmse':np.sqrt((e**2).mean()),'cv_within3':(e.abs()<=3).mean(),'cv_r':np.corrcoef(cv[m],R.meas[m])[0,1],'raw_mae':raw[m].abs().mean(),'cv_mae':e.abs().mean(),'cv_rho':cv[m].corr(R.meas[m],method='spearman')})
T=pd.DataFrame(rows); pd.set_option('display.width',200); print(T.round(3).to_string()); T.to_csv('res/val_allroads_accuracy.csv',index=False)
F=pd.DataFrame({m:{**{f'gen_{k}':v for k,v in fits[m][0].items()},**{k:v for k,v in fits[m][1].items()}} for m in fits}); print(F.round(3)); F.to_csv('res/val_allroads_corrections.csv')
