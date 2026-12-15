"""Sensitivity summary of the national model, with the share >= 60 dB as the main municipal indicator.
usage: agg_rev2.py <sens dir> <estat shp dir> <out dir>"""
import pandas as pd, numpy as np, glob, sys, os, geopandas as gpd, warnings; warnings.filterwarnings('ignore')
D,SHP,OUT=sys.argv[1:4]; os.makedirs(OUT,exist_ok=True)
def load(s,v4=True,cols=None):
    X=pd.concat([pd.read_parquet(f,columns=cols) for f in sorted(glob.glob(f'{D}/{s}/rec_*.parquet'))],ignore_index=True)
    X['muni']=X.PREF.astype(str).str.zfill(2)+X.CITY.astype(str).str.zfill(3)
    tot=X.groupby('KEY_CODE').w.sum()
    if v4:
        allon=X.groupby('KEY_CODE').oncw.transform('all'); X=X[~X.oncw|allon].copy()
        X['w']=X.KEY_CODE.map(tot)/X.KEY_CODE.map(X.groupby('KEY_CODE').size())
    return X.reset_index(drop=True)
dB=lambda E: np.where(E>0,10*np.log10(np.maximum(E,1e-30)),np.nan)
def ind(w,L,floor=40):
    W=w.sum(); Lf=np.clip(np.nan_to_num(L,nan=floor),floor,None)
    return {**{f'p{t}':(w*(L>=t)).sum()/W*100 for t in (45,50,55,60,65)},'Lmean':(w*Lf).sum()/W}
def muni(m,w,L,floor=40):
    Lf=np.clip(np.nan_to_num(L,nan=floor),floor,None)
    g=pd.DataFrame({'m':m,'w':w,'wl':w*Lf,'w60':w*(L>=60),'w55':w*(L>=55)}).groupby('m').sum(); return pd.DataFrame({'Lmean':g.wl/g.w,'p60':g.w60/g.w*100,'p55':g.w55/g.w*100})
X=load('s0'); L=dB(X.E200.values); base=muni(X.muni,X.w,L)
sc={}; rows=[]
def add(name,w,Lx,m=None,floor=40):
    mm=muni(X.muni if m is None else m,w,Lx,floor); sc[name]=mm; rows.append({'scenario':name,**ind(w,Lx,floor)})
add('Main',X.w,L)
for f in (30,35,45): add(f'Floor {f} dB',X.w,L,floor=f)
add('Cutoff 500 m',X.w,dB(X.E500.values)); add('ASJ RTN-Model 2023',X.w,dB(X.E200_23.values))
# keep receptors on carriageways
Y=load('s0',v4=False); add('Receptors on carriageways kept',Y.w,dB(Y.E200.values),m=Y.muni); del Y
for s in ('s1','s2','s3'):
    if glob.glob(f'{D}/{s}/rec_*.parquet'):
        Y=load(s); add(f'Random seed {s[1:]}',Y.w,dB(Y.E200.values),m=Y.muni); del Y
if glob.glob(f'{D}/ground/rec_*.parquet'):
    G=load('ground'); 
    for c,lab in (('E_air','Air absorption (ASJ 2023)'),('E_cg','Air absorption + ground effect, compacted ground'),('E_gl','Air absorption + ground effect, grassland')):
        add(lab,G.w,dB(G[c].values),m=G.muni)
    # distance bands for the ground scenarios
    dist=pd.cut(G.dmin,[0,10,20,50,100,200,np.inf],right=False,labels=['0-10','10-20','20-50','50-100','100-200','>200'])
    B=[]
    for c in ('E200','E_air','E_cg','E_gl'):
        Lg=dB(G[c].values)
        for b,g in G.groupby(dist,observed=True):
            Lb=Lg[g.index]; B.append({'energy':c,'band':b,'pop_share':g.w.sum()/G.w.sum()*100,'p55':(g.w*(Lb>=55)).sum()/g.w.sum()*100,'p60':(g.w*(Lb>=60)).sum()/g.w.sum()*100})
    pd.DataFrame(B).round(3).to_csv(f'{OUT}/ground_distance_bands.csv',index=False); del G
T=pd.DataFrame(rows)
# agreement with the main analysis (municipal)
idx=base.index
def rk(a,b): return a.rank().corr(b.reindex(a.index).rank())
def rchg(a,b,top=100):
    ra=a.rank(ascending=False,method='first'); rb=b.reindex(a.index).rank(ascending=False,method='first')
    return (ra-rb).abs().median(), int(((ra<=top)&(rb<=top)).sum())
for k in ('p60','Lmean','p55'):
    T[f'rho_{k}']=[rk(base[k],sc[n][k]) for n in T.scenario]
for k in ('p60','Lmean'):
    T[f'med_rank_change_{k}']=[rchg(base[k],sc[n][k])[0] for n in T.scenario]; T[f'top100_kept_{k}']=[rchg(base[k],sc[n][k])[1] for n in T.scenario]
# density-adjusted partial Spearman
Gd=pd.concat([gpd.read_file(f,ignore_geometry=True)[['KEY_CODE','PREF','CITY','AREA','JINKO']] for f in sorted(glob.glob(f'{SHP}/r2ka*.shp'))])
Gd['muni']=Gd.PREF.astype(str).str.zfill(2)+Gd.CITY.astype(str).str.zfill(3); Gd=Gd[Gd.AREA>0]; Gd['d']=Gd.JINKO/(Gd.AREA/1e6)
M=Gd.groupby('muni').agg(pop=('JINKO','sum')); M['pwd']=(Gd.JINKO*Gd.d).groupby(Gd.muni).sum()/M['pop']; M=M[M['pop']>0]
ii=idx.intersection(M.index); ld=np.log(M.pwd.loc[ii]).rank()
def part(a,b):
    ra=a.loc[ii].rank(); rb=b.reindex(ii).rank(); ea=ra-np.polyval(np.polyfit(ld,ra,1),ld); eb=rb-np.polyval(np.polyfit(ld,rb,1),ld); return np.corrcoef(ea,eb)[0,1]
for k in ('p60','Lmean'): T[f'partial_rho_{k}']=[part(base[k],sc[n][k]) for n in T.scenario]
print('rho with density: p60 %.3f Lmean %.3f'%(base.p60.loc[ii].rank().corr(M.pwd.loc[ii].rank()),base.Lmean.loc[ii].rank().corr(M.pwd.loc[ii].rank())))
T.round(4).to_csv(f'{OUT}/sensitivity_summary_rev.csv',index=False); print(T.round(3).to_string())
# receptor facts
W=X.w.sum(); F={'pop':W,'noroad200_%':X.w[X.E200==0].sum()/W*100,'below40_with_road_%':X.w[(L<40)].sum()/W*100,'noroad500_%':X.w[X.E500==0].sum()/W*100,
   'within50m_%':X.w[X.dmin<50].sum()/W*100,'within200m_%':X.w[X.dmin<200].sum()/W*100,'municipalities':len(base)}
print(pd.Series(F).round(3).to_string()); pd.Series(F).round(3).to_csv(f'{OUT}/receptor_facts_rev.csv',header=['value'])
