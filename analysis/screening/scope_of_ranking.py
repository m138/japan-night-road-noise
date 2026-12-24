"""National ranking vs ranking within each city at the same total number of residents (or buildings), pooled over 194 cities; extra residents captured; checks."""
from screen_lib import *
sz=D.groupby('city')['pop'].transform('sum'); D['cl']=np.where(D.city.isin(['tokyo23','osaka']),'1 Tokyo23+Osaka',np.where(sz>=5e5,'2 >=500k',np.where(sz>=2e5,'3 200-500k','4 <200k')))
print(D.groupby('cl').agg(cities=('city','nunique'),pop=('pop','sum'),D=('D_60','sum'),D1=('D1_60','sum'),D2=('D2_60','sum')).round(0).to_string())
def frac(F,k,cost,q):
    """Share of each area selected when a share q of cost is taken in order of k (linear within the last area)."""
    o=order(F,k); c=F[cost].values[o].astype(float); s=np.cumsum(c)-c; w=np.clip((q*c.sum()-s)/np.where(c>0,c,1),0,1); w[(c==0)]=(s[c==0]<q*c.sum()); r=np.empty(len(F)); r[o]=w; return r
rows=[]; W={}
for cost in ('pop','nb'):
    for n in ('national model, share','traffic density','population density'):
        k=keys(D,60)[n]; a=frac(D,k,cost,.3); b=np.zeros(len(D))
        for c,i in D.groupby('city').indices.items(): b[i]=frac(D.iloc[i],k[i],cost,.3)
        for lab,w in (('national',a),('within city',b)):
            W[cost,n,lab]=w
            for cl,g in [('all',np.ones(len(D),bool))]+[(c,(D.cl==c).values) for c in sorted(D.cl.unique())]:
                rows.append(dict(cost=cost,rule=n,ranking=lab,cl=cl,pop=100*(w*D['pop'])[g].sum()/D['pop'][g].sum(),bld=100*(w*D.nb)[g].sum()/D.nb[g].sum(),**{x:100*(w*D[f'{x}_60'])[g].sum()/D[f'{x}_60'][g].sum() for x in AL},**{f'n_{x}':(w*D[f'{x}_60'])[g].sum()/1e4 for x in AL}))
R=pd.DataFrame(rows); R.to_csv(O+'national_vs_within_city.csv',index=False); pd.set_option('display.width',250); print(R.round(1).to_string())
# mixtures: half of the budget nationally, a minimum share in every city
k=keys(D,60)['national model, share']
for mn in (.1,.15,.2):
    b=np.zeros(len(D))
    for c,i in D.groupby('city').indices.items(): b[i]=frac(D.iloc[i],k[i],'pop',mn)
    lo,hi=0,1
    for _ in range(40):
        m=(lo+hi)/2; w=np.maximum(b,frac(D,k,'pop',m)); 
        if (w*D['pop']).sum()/D['pop'].sum()>.3: hi=m
        else: lo=m
    print('minimum in each city',mn,{x:round(100*(w*D[f'{x}_60']).sum()/D[f'{x}_60'].sum(),1) for x in AL},'<200k',{x:round(100*(w*D[f'{x}_60'])[D.cl=='4 <200k'].sum()/D[f'{x}_60'][D.cl=='4 <200k'].sum(),1) for x in AL},'pop',round(100*(w*D['pop']).sum()/D['pop'].sum(),2))
for x in AL:
    d=(W['nb','national model, share','national']-W['nb','traffic density','national'])*D[f'{x}_60']; print(x,'extra vs traffic at 30%% of buildings: %.1f 10^4; pts %.1f'%(d.sum()/1e4,100*d.sum()/D[f'{x}_60'].sum()))
C=pd.read_csv(O+'capture_by_city.csv'); V=C[C.D_exposed>=100]; q=D.groupby('city')[['D1_60','D2_60']].sum().loc[V.city]; print('n',len(V),'min D1,D2 exposed',q.min().round(1).to_dict(),(q<50).sum().to_dict())
for x in AL: d=V[f'{x}|national model, share|pop']-V[f'{x}|traffic density|pop']; print(x,'median diff',round(d.median(),2),'n>0',(d>0).sum(),'n<0',(d<0).sum())
q2=q[(q.D2_60>=100)]; V2=V[V.city.isin(q2.index)]; print('D2>=100:',len(V2),[round(V2[f'{x}|national model, share|pop'].median(),1) for x in AL],[round((V2[f'{x}|national model, share|pop']-V2[f'{x}|traffic density|pop']).median(),1) for x in AL])
# small-area size and missed residents (is dilution related to area size / city size?)
D['sel']=W['pop','national model, share','national']>0; print(D.groupby('cl').agg(area_med=('km2','median'),popmed=('pop','median')).round(3).to_string())
E=D[(D.D_60/D.bpop.replace(0,np.nan))>=.1]; print('areas with facade share>=10%:',len(E),'selected %',round(100*E.sel.mean(),1)); print(E.groupby([pd.qcut(E.km2,4),]).agg(sel=('sel','mean'),n=('sel','size')).round(2).to_string())
print('D share of exposed in areas by km2 quartile & class: capture'); D['aq']=pd.qcut(D.km2,4,labels=['q1','q2','q3','q4']); D['cD']=W['pop','national model, share','national']*D.D_60; t=D.groupby(['cl','aq'],observed=True)[['cD','D_60']].sum(); print((100*t.cD/t.D_60).unstack().round(0).to_string())
