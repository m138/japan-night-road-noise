"""Sensitivity: ordinary-road correction re-estimated from measurement points 5-20 m from the section centre line.
National: exact (ordinary-road energy of each receptor rescaled by the change of its region's correction; motorway energy unchanged).
194 cities: national exact; facade model approximated by shifting the whole level by the region's change (no split by road group)."""
import pandas as pd, numpy as np, sys, glob, os
from scipy.stats import spearmanr
sys.path.insert(0,os.path.expanduser('~/noise_lib')); import noise_lib as nl
V=pd.read_csv(os.path.expanduser('~/out/val_block_travel.csv'),dtype={'pref':str}); V['pref']=V.pref.str.zfill(2); V['reg']=V.pref.map(nl.REG)
G=V[V.grp=='gen']; m=(G.dcl>=5)&(G.dcl<20)
dlt=(G[m].groupby('reg').err.mean()-G.groupby('reg').err.mean()).to_dict()   # change of the correction (dB); sources get -dlt
print({k:round(v,3) for k,v in dlt.items()})
L=lambda x: np.clip(np.nan_to_num(np.asarray(x,dtype=float),nan=40.0),40,None)
rows=[]; mun=[]
for f in sorted(glob.glob(os.path.expanduser('~/out/nat_main/rec_*.parquet'))):
    pc=os.path.basename(f)[4:6]; R=pd.read_parquet(f,columns=['KEY_CODE','w','E','Em']); fac=10**(-dlt[nl.REG[pc]]/10)
    E2=R.Em+(R.E-R.Em)*fac
    for lab,E in (('main',R.E),('cal520',E2)):
        Ln=L(np.where(E>0,10*np.log10(np.maximum(E,1e-30)),np.nan))
        d=pd.DataFrame({'muni':R.KEY_CODE.str[:5],'w':R.w,'w55':R.w*(Ln>=55),'w60':R.w*(Ln>=60),'w65':R.w*(Ln>=65)}).groupby('muni').sum().reset_index(); d['lab']=lab; mun.append(d)
M=pd.concat(mun); T=M.groupby('lab')[['w','w55','w60','w65']].sum(); print((T[['w55','w60','w65']].div(T.w,axis=0)*100).round(2))
P=M.pivot_table(index='muni',columns='lab',values=['w','w60']); x=P[('w60','main')]/P[('w','main')]; y=P[('w60','cal520')]/P[('w','cal520')]
print('municipal units',len(P),'rho p60',round(spearmanr(x,y).correlation,4))
# 194 cities
RS=pd.read_csv(os.path.expanduser('~/results/plateauX/city_res_share.csv'),dtype={'city':str}); main=set(RS.city[RS.main])
sys.path.insert(0,os.path.expanduser('~/plateau/code')); import cityinfo
acc={k:np.zeros(3) for k in ['A','A2','D','Dx']}; W={k:0.0 for k in acc}; units=[]
for city in sorted(main):
    pc=cityinfo.info(city)[0]; d=-dlt[nl.REG[pc]]
    R=pd.read_parquet(f'decomp/{city}_rec.parquet'); B=pd.read_parquet(f'decomp/{city}_bld.parquet'); Rn=R[R.kind=='none']
    EA2=R.Em+(R.E-R.Em)*10**(d/10)
    LA=L(R.LA); LA2=L(np.where(EA2>0,10*np.log10(np.maximum(EA2,1e-30)),np.nan))
    LD=np.r_[L(B.max1_h1),L(Rn.LA)]; LDx=np.r_[np.clip(B.max1_h1.values+d,40,None),LA2[(R.kind=='none').values]]
    wD=np.r_[B['pop'].values,Rn.w.values]; muD=np.r_[B.KEY_CODE.str[:5].values,Rn.KEY_CODE.str[:5].values]
    for k,(Lv,w,mu) in {'A':(LA,R.w.values,R.KEY_CODE.str[:5].values),'A2':(LA2,R.w.values,R.KEY_CODE.str[:5].values),'D':(LD,wD,muD),'Dx':(LDx,wD,muD)}.items():
        acc[k]+=np.array([w[Lv>=t].sum() for t in (55,60,65)]); W[k]+=w.sum()
        u=pd.DataFrame({'muni':mu,'w':w,'w60':w*(Lv>=60)}).groupby('muni').sum().reset_index(); u['k']=k; units.append(u)
print('194 cities shares 55/60/65:',{k:np.round(acc[k]/W[k]*100,2).tolist() for k in acc})
U=pd.concat(units).pivot_table(index='muni',columns='k',values=['w','w60'],aggfunc='sum'); mm=U[('w','A')]>=1000
p=lambda k: (U[('w60',k)]/U[('w',k)])[mm]
print('units',int(mm.sum()),'rho A-D',round(spearmanr(p('A'),p('D')).correlation,3),'rho A2-Dx',round(spearmanr(p('A2'),p('Dx')).correlation,3))
pd.DataFrame([{'set':'national','variant':lab,**(T.loc[lab,['w55','w60','w65']]/T.loc[lab,'w']).to_dict()} for lab in T.index]+
             [{'set':'194cities','variant':k,'w55':acc[k][0]/W[k],'w60':acc[k][1]/W[k],'w65':acc[k][2]/W[k]} for k in acc]).to_csv('res/calib520.csv',index=False)
