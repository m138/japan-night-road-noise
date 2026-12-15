"""Partial rank correlation (density adjusted), median rank change and top-100 overlap for the built-land and linear-correction runs."""
import os
import pandas as pd, numpy as np, glob, json, geopandas as gpd, warnings; warnings.filterwarnings('ignore')
M0=pd.read_csv(os.path.expanduser('~/out/nat_main/municipal_main.csv'),dtype={'muni':str}).set_index('muni')
runs={'built':(os.path.expanduser('~/out/nat_built/municipal_built.csv'),os.path.expanduser('~/out/nat_built/summary_built.json')),
      'linear':(os.path.expanduser('~/out/nat_main/municipal_main_linear.csv'),os.path.expanduser('~/out/nat_main/summary_main_linear.json'))}
Gd=pd.concat([gpd.read_file(f,ignore_geometry=True)[['KEY_CODE','PREF','CITY','AREA','JINKO']] for f in sorted(glob.glob(os.path.expanduser('~/data/estat_all/shp/r2ka*.shp')))])
Gd['muni']=Gd.PREF.astype(str).str.zfill(2)+Gd.CITY.astype(str).str.zfill(3); Gd=Gd[Gd.AREA>0]; Gd['d']=Gd.JINKO/(Gd.AREA/1e6)
Md=Gd.groupby('muni').agg(pop=('JINKO','sum')); Md['pwd']=(Gd.JINKO*Gd.d).groupby(Gd.muni).sum()/Md['pop']; Md=Md[Md['pop']>0]
ii=M0.index.intersection(Md.index); ld=np.log(Md.pwd.loc[ii]).rank()
def part(a,b):
    ra=a.loc[ii].rank(); rb=b.reindex(ii).rank(); ea=ra-np.polyval(np.polyfit(ld,ra,1),ld); eb=rb-np.polyval(np.polyfit(ld,rb,1),ld); return np.corrcoef(ea,eb)[0,1]
def rchg(x,y,top=100):
    ra=x.rank(ascending=False,method='first'); rb=y.reindex(x.index).rank(ascending=False,method='first'); return (ra-rb).abs().median(), int(((ra<=top)&(rb<=top)).sum())
rows=[]
for lab,(fm,fs) in runs.items():
    M=pd.read_csv(fm,dtype={'muni':str}).set_index('muni'); S=json.load(open(fs))
    r={'lab':lab,'n_muni':len(M),'p45':S['p45'],'p50':S['p50'],'p55':S['p55'],'p60':S['p60'],'p65':S['p65']}
    for k in ('p60','Lmean'):
        a=M0[k]; b=M[k]; r[f'rho_{k}']=a.corr(b.reindex(a.index),method='spearman'); r[f'partial_{k}']=part(a,b); mc,tp=rchg(a,b); r[f'rankchg_{k}']=mc; r[f'top100_{k}']=tp
    rows.append(r)
O=pd.DataFrame(rows); print(O.round(3).to_string()); O.to_csv(os.path.expanduser('~/stepwise/res/sens_partial_built_linear.csv'),index=False)
