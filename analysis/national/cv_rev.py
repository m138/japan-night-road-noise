"""Correction methods (mean shift vs linear) with leave-one-prefecture-out CV, binned residuals, and residuals by distance.
usage: cv_rev.py <validation csv from validate_rev.py> <out csv (validation points with cross-validated residuals)>"""
import pandas as pd, numpy as np, sys
V=pd.read_csv(sys.argv[1],dtype={'pref':str}); V['pref']=V.pref.str.zfill(2)
import importlib.util; sys.path.insert(0,os.path.expanduser('~/noise_lib')); import noise_lib as nl
V['reg']=V.pref.map(nl.REG); V['rtc']=V.rt.astype(str).str[0].where(V.rt.astype(str).str[0].isin(['1','2']),'other')
V['key']=np.where(V.grp=='gen',V.reg,'mw'+V.rtc)
def fit(T,method):
    P={}
    for k,g in T.groupby('key'):
        if method=='mean': P[k]=(-g.err.mean(),1.0)
        else:
            b,a=np.polyfit(g.est,g.meas,1); P[k]=(a,b)
    return P
def apply(D,P,method):
    if method=='none': return D.est.values
    a=D.key.map({k:v[0] for k,v in P.items()}).values; b=D.key.map({k:v[1] for k,v in P.items()}).values
    return a+b*D.est.values if method=='linear' else D.est.values+a
rows=[]; V['cv_mean']=np.nan; V['cv_linear']=np.nan
for p in V.pref.unique():
    tr=V[V.pref!=p]; te=V.pref==p
    for m in ('mean','linear'): V.loc[te,f'cv_{m}']=apply(V[te],fit(tr,m),m)
V['cv_none']=V.est
def met(e,p,m):
    b=np.polyfit(p,m,1)[0]; return {'n':len(e),'bias':e.mean(),'RMSE':np.sqrt((e**2).mean()),'MAE':e.abs().mean(),'r':np.corrcoef(p,m)[0,1],'slope_meas_on_est':b,'within3':(e.abs()<=3).mean()}
for g in ('gen','mw'):
    D=V[V.grp==g]
    for m in ('none','mean','linear'): rows.append({'grp':g,'method':m,**met(D[f'cv_{m}']-D.meas,D[f'cv_{m}'],D.meas)})
print(pd.DataFrame(rows).round(3).to_string())
# binned residuals (LOPO mean correction) by corrected estimate
for g in ('gen','mw'):
    D=V[V.grp==g].copy(); D['res']=D.cv_mean-D.meas
    bins=[0,50,55,60,65,70,75,200] if g=='gen' else [0,50,55,60,65,70,200]
    D['bin']=pd.cut(D.cv_mean,bins,right=False)
    print(g,'residual (est-meas) by corrected estimate bin, LOPO mean shift'); print(D.groupby('bin',observed=True).res.agg(['count','mean','median','std']).round(2).to_string())
    D['mbin']=pd.cut(D.meas,bins,right=False)
    print(g,'residual by measured level bin'); print(D.groupby('mbin',observed=True).res.agg(['count','mean','median','std']).round(2).to_string())
# distance: dfr = distance from carriageway edge recorded by monitoring; dcl = receptor distance from centre line
D=V[V.grp=='gen'].copy(); D['res']=D.cv_mean-D.meas
D['dbin']=pd.cut(D.dfr,[-0.1,0.5,2,5,10,20,50,500])
print('gen residual by recorded distance from carriageway edge (m)'); print(D.groupby('dbin',observed=True).res.agg(['count','mean','median','std']).round(2).to_string())
D['cbin']=pd.cut(D.dcl,[0,5,10,15,20,30,50,500])
print('gen residual by distance from centre line (m)'); print(D.groupby('cbin',observed=True).res.agg(['count','mean','median','std']).round(2).to_string())
print('dcl quantiles',D.dcl.quantile([.1,.25,.5,.75,.9,.99]).round(1).to_dict(), 'dfr quantiles',D.dfr.quantile([.1,.5,.9,.99]).round(1).to_dict())
b=np.polyfit(np.log10(D.dcl.clip(lower=1)),D.res,1); print('gen: residual ~ log10(dcl) slope %.2f dB per decade'%b[0])
D=V[V.grp=='mw'].copy(); D['res']=D.cv_mean-D.meas
print('mw residual by distance from centre line'); print(D.groupby(pd.cut(D.dcl,[0,10,20,30,50,100,500]),observed=True).res.agg(['count','mean','median','std']).round(2).to_string())
print('mw raw bias by road type',V[V.grp=='mw'].groupby('rtc').err.agg(['count','mean','std']).round(2).to_dict())
V.to_csv(sys.argv[2],index=False)
