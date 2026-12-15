"""Piecewise and distance-dependent corrections under leave-one-prefecture-out CV, and spatial structure of residuals.
usage: cv_more.py <validation csv with lon/lat> <out dir>"""
import os
import pandas as pd, numpy as np, sys
sys.path.insert(0,os.path.expanduser('~/noise_lib')); import noise_lib as nl
V=pd.read_csv(sys.argv[1],dtype={'pref':str}); OUT=sys.argv[2]; V['pref']=V.pref.str.zfill(2)
V['reg']=V.pref.map(nl.REG); V['rtc']=V.rt.astype(str).str[0].where(V.rt.astype(str).str[0].isin(['1','2']),'other')
V['key']=np.where(V.grp=='gen',V.reg,'mw'+V.rtc); V['ld']=np.log10(V.dcl.clip(lower=1))
V['site']=V.pref+'_'+V.jis.astype(str)+'_'+V.point.astype(str)
def design(D,m,knots=None):
    x=D.est.values; X=[np.ones(len(D)),x]
    if m in ('pw','pw_dist'): X.append(np.maximum(x-knots,0))
    if m in ('dist','lin_dist','pw_dist'): X.append(D.ld.values)
    return np.c_[tuple(X)]
def fitpred(tr,te,m):
    out=np.full(len(te),np.nan)
    if m=='none': return te.est.values
    if m=='mean': 
        mu=tr.groupby('key').err.mean(); return te.est.values-te.key.map(mu).values
    if m=='dist':   # mean shift by key + common slope on log distance (fitted on within-key residuals)
        r=tr.err-tr.key.map(tr.groupby('key').err.transform('mean') if False else tr.groupby('key').err.mean())
        g=tr.grp.values; out=te.est.values-te.key.map(tr.groupby('key').err.mean()).values
        for gg in ('gen','mw'):
            s=g==gg; b=np.polyfit(tr.ld.values[s]-tr[s].groupby('key').ld.transform('mean').values,r.values[s],1)[0]
            t=te.grp.values==gg; mld=te.key.map(tr.groupby('key').ld.mean()).values
            out[t]=out[t]-b*(te.ld.values[t]-mld[t])
        return out
    if m=='bin':    # mean shift by key x quintile of the estimate (quintile edges from training data)
        out=np.empty(len(te))
        for k,g in te.groupby('key'):
            t=tr[tr.key==k]; q=np.quantile(t.est,[.2,.4,.6,.8]); bt=np.digitize(t.est,q); mu=pd.Series(t.err.values).groupby(bt).mean()
            out[te.key.values==k]=g.est.values-pd.Series(np.digitize(g.est,q)).map(mu).values
        return out
    for k,g in te.groupby('key'):
        t=tr[tr.key==k]; kn=60.0 if k[:2]!='mw' else 55.0
        X=design(t,{'linear':'lin','pw':'pw','lin_dist':'lin_dist','pw_dist':'pw_dist'}[m] if m!='linear' else 'lin',kn)
        beta=np.linalg.lstsq(X,t.meas.values,rcond=None)[0]
        out[te.key.values==k]=design(g,{'linear':'lin'}.get(m,m),kn)@beta
    return out
methods=['none','mean','linear','pw','bin','dist','lin_dist','pw_dist']
for m in methods: V[f'cv_{m}']=np.nan
for p in V.pref.unique():
    tr=V[V.pref!=p]; te=V.pref==p
    for m in methods: V.loc[te,f'cv_{m}']=fitpred(tr,V[te],m)
rows=[]
for g in ('gen','mw'):
    D=V[V.grp==g]
    for m in methods:
        pr=D[f'cv_{m}']; e=pr-D.meas; b=np.polyfit(pr,D.meas,1)[0]
        # residual trend with distance and in the tails
        tl=e[pr<np.quantile(pr,.2)].mean(); th=e[pr>np.quantile(pr,.8)].mean(); far=e[D.dcl>30].mean()
        rows.append({'grp':g,'method':m,'n':len(e),'bias':e.mean(),'RMSE':np.sqrt((e**2).mean()),'MAE':e.abs().mean(),'r':np.corrcoef(pr,D.meas)[0,1],
                     'slope_meas_on_est':b,'within3':(e.abs()<=3).mean()*100,'res_low20':tl,'res_high20':th,'res_dcl_gt30':far})
R=pd.DataFrame(rows).round(3); print(R.to_string()); R.to_csv(f'{OUT}/cv_correction_methods.csv',index=False)
# spatial structure: site-mean residual after LOPO mean shift (ordinary roads), correlogram by distance class
D=V[V.grp=='gen'].copy(); D['res']=D.cv_mean-D.meas
S=D.groupby('site').agg(res=('res','mean'),lon=('lon','mean'),lat=('lat','mean'),reg=('reg','first'),pref=('pref','first')).dropna()
x=np.radians(S.lon.values)*6371*np.cos(np.radians(35)); y=np.radians(S.lat.values)*6371
from scipy.spatial import cKDTree
T=cKDTree(np.c_[x,y]); pairs=T.query_pairs(100,output_type='ndarray'); d=np.hypot(x[pairs[:,0]]-x[pairs[:,1]],y[pairs[:,0]]-y[pairs[:,1]])
r=S.res.values-S.res.mean(); var=r.var()
# same within prefecture-level mean removed as well (what is left after a prefecture-level correction)
r2=(S.res-S.groupby('pref').res.transform('mean')).values
rows=[]
for lo,hi in ((0,0.5),(0.5,1),(1,2),(2,5),(5,10),(10,20),(20,50),(50,100)):
    s=(d>=lo)&(d<hi); a,b=pairs[s,0],pairs[s,1]
    rows.append({'km':f'{lo}-{hi}','pairs':int(s.sum()),'moran_like':(r[a]*r[b]).mean()/var,'corr':np.corrcoef(r[a],r[b])[0,1] if s.sum()>2 else np.nan,
                 'corr_within_pref_demeaned':np.corrcoef(r2[a],r2[b])[0,1] if s.sum()>2 else np.nan})
C=pd.DataFrame(rows).round(3); print('sites',len(S)); print(C.to_string()); C.to_csv(f'{OUT}/residual_correlogram.csv',index=False)
# can local spatial structure be exploited? 10-fold by site: block mean shift vs + IDW of neighbouring site residuals (<=5 km, other folds only)
rng=np.random.default_rng(20261214); sites=S.index.values; fold=pd.Series(rng.integers(0,10,len(sites)),index=sites)
D['fold']=D.site.map(fold); out=[]
for R_km in (1,2,5):
    pred=np.full(len(D),np.nan); base=np.full(len(D),np.nan)
    for f in range(10):
        tr=D[D.fold!=f]; te=(D.fold==f).values
        mu=tr.groupby('key').err.mean()
        b0=D.est.values[te]-pd.Series(D.key.values[te]).map(mu).values; base[te]=b0
        trS=tr.assign(r=tr.est-tr.key.map(mu)-tr.meas).groupby('site').agg(r=('r','mean'),lon=('lon','mean'),lat=('lat','mean')).dropna()
        tx=np.radians(trS.lon.values)*6371*np.cos(np.radians(35)); ty=np.radians(trS.lat.values)*6371; TT=cKDTree(np.c_[tx,ty])
        qx=np.radians(D.lon.values[te])*6371*np.cos(np.radians(35)); qy=np.radians(D.lat.values[te])*6371
        adj=np.zeros(te.sum())
        for i,nb in enumerate(TT.query_ball_point(np.c_[qx,qy],R_km)):
            if nb:
                dd=np.hypot(tx[nb]-qx[i],ty[nb]-qy[i]); w=1/np.maximum(dd,0.05)**2; adj[i]=(w*trS.r.values[nb]).sum()/w.sum()*len(nb)/(len(nb)+3)  # shrunk toward 0
        pred[te]=b0-adj
    e0=base-D.meas.values; e1=pred-D.meas.values
    out.append({'radius_km':R_km,'RMSE_block_mean':np.sqrt(np.nanmean(e0**2)),'RMSE_plus_local_IDW':np.sqrt(np.nanmean(e1**2))})
O=pd.DataFrame(out).round(3); print(O.to_string()); O.to_csv(f'{OUT}/local_residual_correction.csv',index=False)
V.to_csv(f'{OUT}/cv_more_points.csv',index=False)
