"""National shares if the bias correction is re-estimated with all census sections within 200 m of each monitoring point.
Ordinary-road energy rescaled by the change of the region's correction (exact up to sources across region borders); motorway energy
rescaled by the smallest and the largest change among the three motorway types (bounds, because motorway energy is stored as one sum)."""
import pandas as pd, numpy as np, glob, os, sys
from scipy.stats import spearmanr
sys.path.insert(0,os.path.expanduser('~/noise_lib')); import noise_lib as nl
F=pd.read_csv('res/val_allroads_corrections.csv',index_col=0); d=F['all']-F['single']
dg={k[4:]:v for k,v in d.items() if k.startswith('gen_')}; dm=[d['mw1'],d['mw2'],d['mwother']]
L=lambda E: np.clip(np.nan_to_num(np.where(E>0,10*np.log10(np.maximum(E,1e-30)),np.nan),nan=40),40,None)
mun=[]
for f in sorted(glob.glob(os.path.expanduser('~/out/nat_main/rec_*.parquet'))):
    pc=os.path.basename(f)[4:6]; R=pd.read_parquet(f,columns=['KEY_CODE','w','E','Em']); g=10**(-dg[nl.REG[pc]]/10)
    for lab,E in (('main',R.E),('lo',(R.E-R.Em)*g+R.Em*10**(-min(dm)/10)),('hi',(R.E-R.Em)*g+R.Em*10**(-max(dm)/10))):
        Ln=L(E.values); x=pd.DataFrame({'muni':R.KEY_CODE.str[:5],'w':R.w,'w55':R.w*(Ln>=55),'w60':R.w*(Ln>=60),'w65':R.w*(Ln>=65)}).groupby('muni').sum().reset_index(); x['lab']=lab; mun.append(x)
M=pd.concat(mun); T=M.groupby('lab')[['w','w55','w60','w65']].sum(); print((T[['w55','w60','w65']].div(T.w,axis=0)*100).round(2))
P=M.pivot_table(index='muni',columns='lab',values=['w','w60'])
for lab in ('lo','hi'): print(lab,'municipal rho p60',round(spearmanr(P[('w60','main')]/P[('w','main')],P[('w60',lab)]/P[('w',lab)]).correlation,4))
