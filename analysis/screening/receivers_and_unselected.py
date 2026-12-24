"""Equal numbers of facade receptors (computing load), and exposed residents outside the selected small areas (national model, 30% of residents)."""
from screen_lib import *
import geopandas as gpd, shapely
print('receptors',D.nrec.sum()/1e6,'M; per building',D.nrec.sum()/D.nb.sum())
Q=[.1,.2,.3,.4,.5]; rows=[]
for unit,F in (('small area',D),('municipality',M)):
    K=keys(F,60)
    for a in AL:
        for n,k in {**K,'national model, number per receptor':div(F.A_60.values,F.nrec.values),'population per receptor':div(F['pop'].values,F.nrec.values)}.items():
            for q,v in zip(Q,curve(F,order(F,k),'nrec',f'{a}_60',Q)): rows.append((unit,a,n,q,v))
R=pd.DataFrame(rows,columns=['unit','alloc','rule','q','captured']); R.to_csv(O+'capture_equal_receptors.csv',index=False); pd.set_option('display.width',250)
for u in ('small area','municipality'): print(u); print(R[(R.unit==u)&R.q.isin([.2,.3,.4])].pivot_table(index='rule',columns=['alloc','q'],values='captured',sort=False).round(1).to_string())
# costs of the selected 30% of residents
for n in ('national model, share','population density','traffic density','national model, number per building'):
    o=order(D,keys(D,60)[n]); m=np.cumsum(D['pop'].values[o])/D['pop'].sum()<=.3; print(n,'buildings %.1f receptors %.1f areas %.1f'%(100*D.nb.values[o][m].sum()/D.nb.sum(),100*D.nrec.values[o][m].sum()/D.nrec.sum(),100*m.mean()))
o=order(D,keys(D,60)['national model, share']); m=np.cumsum(D['pop'].values[o])/D['pop'].sum()<=.3; sel=np.zeros(len(D),bool); sel[o[m]]=True; D['sel']=sel
print('A share at cut',D.p60[sel].min(), 'areas with A=0:',(D.p60==0).mean())
E=pd.read_parquet(O+'exposed_buildings.parquet').merge(D[['KEY_CODE','sel','p60','p55','pop','km2','len','vkm']].rename(columns={'pop':'apop'}),on='KEY_CODE',how='left')
print('unmatched pop',E.loc[E.sel.isna(),'pop'].sum()); E=E.dropna(subset=['sel'])
C=gpd.read_parquet(f'{H}/data/geo/traffic_census_2021_converted.parquet'); print([c for c in C.columns][:40])
VC='２４時間自動車類交通量（上下合計）／合計（台）'; g=C.geometry.to_crs(6677) ; C2=C.assign(vol=C[VC]).set_geometry(g); C2=C2[~C2.geometry.is_empty&C2.geometry.notna()]
E['zone']=0; P=gpd.GeoSeries(gpd.points_from_xy(E.lon,E.lat),crs=4326)
# local distances: plane-rectangular zone distortion is avoided with UTM by 6-degree zone
d=np.full(len(E),np.nan); v=np.full(len(E),np.nan); ix=np.full(len(E),-1)
for z in (51,52,53,54,55):
    k=np.where(np.floor((E.lon.values+180)/6).astype(int)+1==z)[0]
    if not len(k): continue
    q=P.iloc[k].to_crs(32600+z); b=P.iloc[k].total_bounds; K=C.cx[b[0]-.02:b[2]+.02,b[1]-.02:b[3]+.02].to_crs(32600+z); t=shapely.STRtree(K.geometry.values); i,dd=t.query_nearest(q.values,return_distance=True,all_matches=False); d[k[i[0]]]=dd; ix[k[i[0]]]=K.index.values[i[1]]
E['dist']=d; E['road']=ix; E['vol']=C[VC].reindex(E.road).values; E.to_parquet(O+'exposed_buildings_features.parquet')
def w(x,mm): return 100*np.average(x,weights=mm)
for lab,s in (('in',E.sel.astype(bool)),('out',~E.sel.astype(bool))):
    e=E[s]; W=e['pop'].values; f=lambda x:round(w(np.asarray(x),W),1)
    print(lab,'residents',round(W.sum()),'share %.1f'%(100*W.sum()/E['pop'].sum()),'dist<=20',f(e.dist<=20),'20-50',f((e.dist>20)&(e.dist<=50)),'>50',f(e.dist>50),'apt',f(e.apt),'level 60-63',f(e['max']<63),'>=65',f(e['max']>=65),'A share 0',f(e.p60==0),'A>0 to .1',f((e.p60>0)&(e.p60<=.1)),'A .1+',f(e.p60>.1),'no road in area',f(e.len<=0),'vol>=20000',f(e.vol>=20000),'vol<10000',f(e.vol<10000),
      'med dens',np.round(e.apop.div(e.km2).sort_values().iloc[len(e)//2]),'area km2 med',round(e.km2.median(),2),'tokyo23+osaka',f(e.city.isin(['tokyo23','osaka'])))
D['cl']=pd.cut(D.groupby('city')['pop'].transform('sum'),[0,1e5,2e5,5e5,1e8],labels=['<100k','100-200k','200-500k','500k+']); D['cl']=D.cl.astype(str).where(~D.city.isin(['tokyo23','osaka']),'Tokyo23+Osaka')
r=D.groupby('cl').apply(lambda x:pd.Series({'pop':x['pop'].sum()/1e6,'selected pop %':100*x.loc[x.sel,'pop'].sum()/x['pop'].sum(),**{f'cap {a}':100*x.loc[x.sel,f'{a}_60'].sum()/x[f'{a}_60'].sum() for a in AL},'missed D':x.loc[~x.sel,'D_60'].sum(),'D share %':100*x.D_60.sum()/x.bpop.sum()}),include_groups=False); print(r.round(1).to_string())
x=D[~D.sel&(D.bpop>0)]; print('missed areas',len(D)-sel.sum(),'with facade share>=10%:',(x.D_60/x.bpop>=.1).sum(),'holding % of missed',round(100*x.D_60[x.D_60/x.bpop>=.1].sum()/x.D_60.sum(),1)); print('missed residents per missed area',x.D_60.sum()/len(x),'; selected',D.D_60[sel].sum()/sel.sum())
s=np.sort(x.D_60.values)[::-1]; print('half of missed in %.1f%% of missed areas'%(100*(np.cumsum(s)<=s.sum()/2).mean()))
E2=D[~D.sel]; print('missed with A share >0',round(100*E2.D_60[E2.p60>0].sum()/E2.D_60.sum(),1)); print('exposed in areas with A=0:',{a:round(100*D[f"{a}_60"][D.p60==0].sum()/D[f"{a}_60"].sum(),1) for a in AL})
