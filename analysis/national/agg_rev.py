"""Aggregate receptor-level output of national_rev.py.
usage: agg_rev.py <run dir> <validation csv used for that run> <label> [linear]
Writes <run dir>/summary_<label>.json and municipal_<label>.csv"""
import os
import pandas as pd, numpy as np, glob, sys, json
sys.path.insert(0,os.path.expanduser('~/noise_lib')); import noise_lib as nl
R,VALF,LAB=sys.argv[1:4]; LIN=len(sys.argv)>4 and sys.argv[4]=='linear'
rec=pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(f'{R}/rec_*.parquet'))],ignore_index=True)
rec['pref']=rec.KEY_CODE.astype(str).str[:2]; rec['muni']=rec.KEY_CODE.astype(str).str[:5]
Eg=(rec.E-rec.Em).clip(lower=0).values; Em=rec.Em.values
if LIN:
    V=pd.read_csv(VALF,dtype={'pref':str}); V['pref']=V.pref.str.zfill(2); V['reg']=V.pref.map(nl.REG)
    V['rtc']=V.rt.astype(str).str[0].where(V.rt.astype(str).str[0].isin(['1','2']),'other')
    V['key']=np.where(V.grp=='gen',V.reg,'mw'+V.rtc); V['estc']=V.est-V.groupby('key').err.transform('mean')
    P={}
    for k,g in V[V.grp=='gen'].groupby('reg'): b,a=np.polyfit(g.estc,g.meas,1); P[k]=(a,b)
    gm=V[V.grp=='mw']; bm,am=np.polyfit(gm.estc,gm.meas,1)
    reg=rec.pref.map(nl.REG).values
    a=pd.Series(reg).map({k:v[0] for k,v in P.items()}).values; b=pd.Series(reg).map({k:v[1] for k,v in P.items()}).values
    with np.errstate(divide='ignore'):
        Lg=np.where(Eg>0,a+b*10*np.log10(np.maximum(Eg,1e-30)),-np.inf); Lm=np.where(Em>0,am+bm*10*np.log10(np.maximum(Em,1e-30)),-np.inf)
    E=10**(Lg/10)+10**(Lm/10); print('linear params gen',{k:(round(v[0],2),round(v[1],3)) for k,v in P.items()},'mw',round(am,2),round(bm,3))
else: E=Eg+Em
Ln=np.where(E>0,10*np.log10(np.maximum(E,1e-30)),np.nan); rec['Ln']=Ln; w=rec.w.values; W=w.sum()
out={'label':LAB,'receptors':int(len(rec)),'pop':float(W)}
for t in (45,50,55,60,65): out[f'p{t}']=float(w[(Ln>=t)].sum()/W*100)
for fl in (30,35,40,45): out[f'Lmean_floor{fl}']=float(np.average(np.clip(np.nan_to_num(Ln,nan=fl),fl,None),weights=w))
out['share_no_road_200m']=float(w[np.isnan(Ln)].sum()/W*100); out['share_below40']=float(w[np.isnan(Ln)|(Ln<40)].sum()/W*100)
out['share_within50m_road']=float(w[rec.dn.values<=50].sum()/W*100); out['share_within200m_road']=float(w[rec.dn.values<=200].sum()/W*100)
print(json.dumps(out,indent=1)); json.dump(out,open(f'{R}/summary_{LAB}.json','w'),indent=1)
rec['Lf']=np.clip(np.nan_to_num(Ln,nan=40),40,None)
for t in (45,50,55,60,65): rec[f'w{t}']=w*(np.nan_to_num(Ln,nan=0)>=t)
rec['wL']=w*rec.Lf
M=rec.groupby('muni')[['w','w45','w50','w55','w60','w65','wL']].sum()
for t in (45,50,55,60,65): M[f'p{t}']=M[f'w{t}']/M.w*100
M['Lmean']=M.wL/M.w; M[['w','p45','p50','p55','p60','p65','Lmean']].to_csv(f'{R}/municipal_{LAB}.csv')
# distance bands
rec['db']=pd.cut(rec.dn,[-1,10,20,50,100,200,1e9],labels=['0-10','10-20','20-50','50-100','100-200','>200'])
B=rec.groupby('db',observed=True).apply(lambda x: pd.Series({'pop_share':x.w.sum()/W*100,'p55':x.w[x.Ln>=55].sum()/x.w.sum()*100,'p60':x.w[x.Ln>=60].sum()/x.w.sum()*100,'Lmean':np.average(x.Lf,weights=x.w)}))
print(B.round(2).to_string()); B.to_csv(f'{R}/distance_bands_{LAB}.csv')
