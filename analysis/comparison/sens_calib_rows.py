import pandas as pd, numpy as np, glob, os, sys
from scipy.stats import spearmanr
sys.path.insert(0,os.path.expanduser('~/noise_lib')); import noise_lib as nl
V=pd.read_csv(os.path.expanduser('~/out/val_block_travel.csv'),dtype={'pref':str}); V['pref']=V.pref.str.zfill(2); V['reg']=V.pref.map(nl.REG); G=V[V.grp=='gen']; m=(G.dcl>=5)&(G.dcl<20)
d520=(G[m].groupby('reg').err.mean()-G.groupby('reg').err.mean()).to_dict()
F=pd.read_csv('res/val_allroads_corrections.csv',index_col=0); d=F['all']-F['single']; dga={k[4:]:v for k,v in d.items() if k.startswith('gen_')}; dm=[d['mw1'],d['mw2'],d['mwother']]
def Lv(E): return np.clip(np.nan_to_num(np.where(E>0,10*np.log10(np.maximum(E,1e-30)),np.nan),nan=40),40,None)
mun=[]
for f in sorted(glob.glob(os.path.expanduser('~/out/nat_main/rec_*.parquet'))):
    pc=os.path.basename(f)[4:6]; R=pd.read_parquet(f,columns=['KEY_CODE','w','E','Em']); r=nl.REG[pc]; Eg=R.E-R.Em
    S={'main':R.E,'cal520':R.Em+Eg*10**(-d520[r]/10),'all_lo':Eg*10**(-dga[r]/10)+R.Em*10**(-min(dm)/10),'all_hi':Eg*10**(-dga[r]/10)+R.Em*10**(-max(dm)/10)}
    for lab,E in S.items():
        L=Lv(E.values); x=pd.DataFrame({'muni':R.KEY_CODE.str[:5],'w':R.w,'wl':R.w*L,'w55':R.w*(L>=55),'w60':R.w*(L>=60),'w65':R.w*(L>=65)}).groupby('muni').sum().reset_index(); x['lab']=lab; mun.append(x)
M=pd.concat(mun); T=M.groupby('lab')[['w','wl','w55','w60','w65']].sum()
out=pd.DataFrame({'p55':T.w55/T.w*100,'p60':T.w60/T.w*100,'p65':T.w65/T.w*100,'Lmean':T.wl/T.w})
P=M.pivot_table(index='muni',columns='lab',values=['w','wl','w60'])
for lab in out.index:
    out.loc[lab,'rho_p60']=spearmanr(P[('w60','main')]/P[('w','main')],P[('w60',lab)]/P[('w',lab)]).correlation
    out.loc[lab,'rho_Lmean']=spearmanr(P[('wl','main')]/P[('w','main')],P[('wl',lab)]/P[('w',lab)]).correlation
print(out.round(3)); out.to_csv('res/sens_calibration_rows.csv')
