"""In Osaka, Hyogo and Wakayama, compare the national model (random receptors; built-up placement) with receptors at the most exposed
facade of residential buildings (detailed model, same sources and correction), unscreened and with 10 dB screening.
Outputs distance distribution, levels by distance band, municipal agreement and its dependence on urbanity."""
import os
import pandas as pd, numpy as np, geopandas as gpd, glob, sys, json
OUT=os.path.expanduser('~/out/a2'); import os; os.makedirs(OUT,exist_ok=True)
P=['27','28','30']
def lvl(E): return np.where(E>0,10*np.log10(np.maximum(E,1e-30)),np.nan)
sets={}
for lab,d in (('national_random',os.path.expanduser('~/out/nat_main')),('national_builtup',os.path.expanduser('~/out/nat_built'))):
    r=pd.concat([pd.read_parquet(f'{d}/rec_{p}.parquet') for p in P]); r['Ln']=lvl(r.E.values); r['muni']=r.KEY_CODE.astype(str).str[:5]; sets[lab]=r[['muni','w','Ln','dn']]
D=pd.concat([pd.read_parquet(os.path.expanduser(f'~/out/detailed/receptors_{p}.parquet')) for p in P])
D['muni']=D.muni_code.astype(str); D['w']=D['pop']
sets['facade_unscreened']=D.assign(Ln=lvl((D.E_open+D.E_blk).values))[['muni','w','Ln','dn','kind']]
sets['facade_screened10']=D.assign(Ln=D.Ln_A10)[['muni','w','Ln','dn','kind']]
bands=[-1,10,20,50,100,200,1e9]; labs=['0-10','10-20','20-50','50-100','100-200','>200']
rows=[]
for k,r in sets.items():
    r=r.copy(); r['db']=pd.cut(r.dn,bands,labels=labs); W=r.w.sum(); Lf=np.clip(np.nan_to_num(r.Ln,nan=40),40,None)
    rows.append({'set':k,'band':'all','pop_share':100.0,**{f'p{t}':r.w[r.Ln>=t].sum()/W*100 for t in (50,55,60,65)},'Lmean':np.average(Lf,weights=r.w)})
    for b,g in r.groupby('db',observed=True):
        Lg=np.clip(np.nan_to_num(g.Ln,nan=40),40,None)
        rows.append({'set':k,'band':b,'pop_share':g.w.sum()/W*100,**{f'p{t}':g.w[g.Ln>=t].sum()/g.w.sum()*100 for t in (50,55,60,65)},'Lmean':np.average(Lg,weights=g.w)})
T=pd.DataFrame(rows); T.round(2).to_csv(f'{OUT}/distance_bands_3pref.csv',index=False); print(T.round(1).to_string())
# municipal
def mun(r):
    r=r.copy(); r['Lf']=np.clip(np.nan_to_num(r.Ln,nan=40),40,None)
    g=r.groupby('muni'); W=g.w.sum()
    out=pd.DataFrame({'pop':W,'Lmean':(r.w*r.Lf).groupby(r.muni).sum()/W})
    for t in (55,60): out[f'p{t}']=(r.w*(r.Ln>=t)).groupby(r.muni).sum()/W*100
    return out
M={k:mun(r) for k,r in sets.items()}
A=pd.concat([gpd.read_file(os.path.expanduser(f'~/data/estat_all/shp/r2ka{p}.shp')) for p in P]); A=A[A.HCODE==8101]
A['muni']=A.PREF.astype(str)+A.CITY.astype(str).str.zfill(3); A['area_km2']=A.to_crs(6677).area/1e6
U=A.groupby('muni').agg(area=('area_km2','sum'),pop=('JINKO','sum'),nsa=('KEY_CODE','nunique')); U['dens']=U['pop']/U.area; U['sa_area']=U.area/U.nsa
ref=M['facade_screened10']; res=[]
for k in ('national_random','national_builtup','facade_unscreened'):
    for c in ('p55','p60','Lmean'):
        j=pd.concat([M[k][c].rename('x'),ref[c].rename('y'),U.dens],axis=1).dropna(); j=j[j.index.isin(ref.index)]
        d=j.x-j.y; tert=pd.qcut(np.log(j.dens),3,labels=['low','mid','high'])
        res.append({'set':k,'indicator':c,'n':len(j),'spearman':j.x.corr(j.y,method='spearman'),'pearson':j.x.corr(j.y),'mean_diff':d.mean(),
                    'diff_low_density':d[tert=='low'].mean(),'diff_high_density':d[tert=='high'].mean(),
                    'rho_diff_vs_logdens':d.corr(np.log(j.dens),method='spearman'),
                    **{f'spearman_{t}':j.x[tert==t].corr(j.y[tert==t],method='spearman') for t in ('low','mid','high')}})
R=pd.DataFrame(res); R.round(3).to_csv(f'{OUT}/municipal_agreement_3pref.csv',index=False); print(R.round(3).to_string())
pd.concat({k:v for k,v in M.items()},axis=1).round(3).to_csv(f'{OUT}/municipal_values_3pref.csv')
# receptors per small area: national random
r=pd.concat([pd.read_parquet(f) for f in glob.glob(os.path.expanduser('~/out/nat_main/rec_*.parquet'))],ignore_index=True)
n=r.groupby('KEY_CODE').size(); w=r.groupby('KEY_CODE').w.sum()
print('small areas',len(n),'with 1 receptor',int((n==1).sum()),'pop share %.3f%%'%(w[n==1].sum()/w.sum()*100),'with <=5: %.2f%% of pop'%(w[n<=5].sum()/w.sum()*100))
