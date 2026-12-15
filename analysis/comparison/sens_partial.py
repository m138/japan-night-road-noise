import pandas as pd, numpy as np, glob, os, sys, geopandas as gpd, warnings; warnings.filterwarnings('ignore')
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
        L=Lv(E.values); x=pd.DataFrame({'muni':R.KEY_CODE.str[:5],'w':R.w,'wl':R.w*L,'w45':R.w*(L>=45),'w50':R.w*(L>=50),'w60':R.w*(L>=60)}).groupby('muni').sum().reset_index(); x['lab']=lab; mun.append(x)
M=pd.concat(mun); T=M.groupby('lab')[['w','w45','w50']].sum()
P=M.pivot_table(index='muni',columns='lab',values=['w','wl','w60'])
Gd=pd.concat([gpd.read_file(f,ignore_geometry=True)[['KEY_CODE','PREF','CITY','AREA','JINKO']] for f in sorted(glob.glob(os.path.expanduser('~/data/estat_all/shp/r2ka*.shp')))])
Gd['muni']=Gd.PREF.astype(str).str.zfill(2)+Gd.CITY.astype(str).str.zfill(3); Gd=Gd[Gd.AREA>0]; Gd['d']=Gd.JINKO/(Gd.AREA/1e6)
Md=Gd.groupby('muni').agg(pop=('JINKO','sum')); Md['pwd']=(Gd.JINKO*Gd.d).groupby(Gd.muni).sum()/Md['pop']; Md=Md[Md['pop']>0]
ii=P.index.intersection(Md.index); ld=np.log(Md.pwd.loc[ii]).rank()
def part(a,b):
    ra=a.loc[ii].rank(); rb=b.reindex(ii).rank(); ea=ra-np.polyval(np.polyfit(ld,ra,1),ld); eb=rb-np.polyval(np.polyfit(ld,rb,1),ld); return np.corrcoef(ea,eb)[0,1]
def rchg(x,y,top=100):
    ra=x.rank(ascending=False,method='first'); rb=y.reindex(x.index).rank(ascending=False,method='first'); return (ra-rb).abs().median(), int(((ra<=top)&(rb<=top)).sum())
rows=[]
for lab in ['cal520','all_lo','all_hi']:
    r={'lab':lab,'p45':T.loc[lab,'w45']/T.loc[lab,'w']*100,'p50':T.loc[lab,'w50']/T.loc[lab,'w']*100}
    for k,c in (('p60','w60'),('Lmean','wl')):
        a=P[(c,'main')]/P[('w','main')]; b=P[(c,lab)]/P[('w',lab)]; r[f'partial_{k}']=part(a,b); mc,tp=rchg(a,b); r[f'rankchg_{k}']=mc; r[f'top100_{k}']=tp
    rows.append(r)
O=pd.DataFrame(rows); print(O.round(3).to_string()); O.to_csv('res/sens_calibration_partial.csv',index=False)
