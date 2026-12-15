"""Summaries for the PLATEAU facade check over all cities.
Sets: 'main' = cities where >= 90% of residents were allocated to buildings recorded as residential; 'all' = every city.
Units: municipality, or ward in the 23 special wards and designated cities. Size classes by unit population.
usage: analyzeX.py <compare dir> <out dir>"""
import pandas as pd, numpy as np, sys, os, glob, json, pyogrio
from scipy.stats import spearmanr
CMP,OUT=sys.argv[1:3]; os.makedirs(OUT,exist_ok=True); H=os.path.expanduser('~/plateau')
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import cityinfo
C=pd.read_csv(f'{CMP}/city_summary.csv',dtype={'city':str}); W=pd.read_csv(f'{CMP}/ward_values.csv',dtype={'city':str,'muni':str})
D=pd.read_csv(f'{CMP}/distance_bands.csv',dtype={'city':str})
cities=sorted(C.city.unique())
# residential allocation share per city
res={}
for c in cities:
    A=pd.read_csv(f'{H}/alloc/{c}_smallareas.csv',dtype={'KEY_CODE':str}); res[c]=A.JINKO[A.kind=='res'].sum()/max(A.JINKO[A.kind!='nopop'].sum(),1)
R=pd.DataFrame({'city':list(res),'res_share':list(res.values())}); R['name']=R.city.map(lambda c:cityinfo.info(c)[3]); R['main']=R.res_share>=0.9
R.to_csv(f'{OUT}/city_res_share.csv',index=False)
main=set(R.city[R.main])
# unit area for density (km2) from census small areas
pcs=sorted({cityinfo.info(c)[0] for c in cities}); ar={}
for pc in pcs:
    d=pyogrio.read_dataframe(f'{os.path.expanduser("~/data")}/estat_all/shp/r2ka{pc}.shp',read_geometry=False,columns=['PREF','CITY','HCODE','AREA'])
    d=d[d.HCODE==8101]; ar.update((d.groupby(d.PREF+d.CITY).AREA.sum()/1e6).to_dict())
P=W.pivot_table(index=['city','muni'],columns='variant',values=['p55','p60','p65','Lmean','pop']).reset_index()
P.columns=['_'.join([a for a in col if a]) for col in P.columns]
P['upop']=P.pop_national; P['area']=P.muni.map(ar); P['dens']=P.upop/P.area
ward=P.muni.str[2:].astype(int).between(101,199)&(P.muni.str[:2]!='13')|P.muni.str[:2].eq('13')&P.muni.str[2:].astype(int).between(101,123)
P['cls']=np.select([ward,P.upop>=200000,P.upop>=50000],['ward','city200k','city50k'],'small')
P['main']=P.city.isin(main); P.to_csv(f'{OUT}/unit_values.csv',index=False)
rows=[]; ag=[]
def pooled(name,cs,units=None):
    X=C[C.city.isin(cs)]
    for v in ['national','facade_open','facade','facade_floor']:
        x=X[X.variant==v]; w=x['pop']
        r={'set':name,'variant':v,'ncity':x.city.nunique(),'pop':w.sum()}
        for k in ['p55','p60','p65']: r[k]=np.average(x[k],weights=w)
        r['Lmean']=np.average(x.Lmean,weights=w)
        d=D[D.city.isin(cs)&(D.variant==v)]; n20=d.band.isin(['0-10','10-20'])
        r['near20']=d[n20]['pop'].sum()/d['pop'].sum(); r['p60_within20']=d[n20].pop60.sum()/max(d.pop60.sum(),1e-9)
        rows.append(r)
def agree(name,U):
    U=U[U.upop>=1000]
    for v in ['facade','facade_open','facade_floor']:
        for ind in ['p55','p60','p65','Lmean']:
            x=U[f'{ind}_national']; y=U[f'{ind}_{v}']; m=x.notna()&y.notna()
            if m.sum()<5: continue
            dd=(y-x)[m]; ag.append({'set':name,'variant':v,'ind':ind,'n':int(m.sum()),'rho':spearmanr(x[m],y[m]).correlation,
                       'mean_diff':np.average(dd,weights=U.upop[m]),'rho_diff_density':spearmanr(dd,U.dens[m]).correlation})
pooled('main',sorted(main)); pooled('all',cities); pooled('new_main',sorted(main-set(cityinfo.LEG))); pooled('legacy5',['tokyo23','osaka','nagoya','sapporo','fukuoka'])
agree('main',P[P.main]); agree('all',P); agree('new_main',P[P.main&~P.city.isin(list(cityinfo.LEG))])
for cl in ['ward','city200k','city50k','small']:
    U=P[P.main&(P.cls==cl)]; agree('main_'+cl,U)
    if U.upop.sum()<=0: continue
    # pooled shares by class from unit values
    for v in ['national','facade','facade_floor','facade_open']:
        w=U.upop; rows.append({'set':'main_'+cl,'variant':v,'ncity':U.city.nunique(),'nunit':len(U),'pop':w.sum(),**{k:np.average(U[f'{k}_{v}'],weights=w) for k in ['p55','p60','p65','Lmean']}})
S=pd.DataFrame(rows); A=pd.DataFrame(ag); S.to_csv(f'{OUT}/summary_sets.csv',index=False); A.to_csv(f'{OUT}/unit_agreement.csv',index=False)
pd.set_option('display.width',200)
print(R.main.value_counts().to_dict(), 'main pop', round(C[(C.variant=='national')&C.city.isin(main)]['pop'].sum()))
print(S.round(4).to_string()); print(A[A.variant=='facade'].round(3).to_string())
