"""Table S14 of the paper (details of the screening analysis) as markdown, from the outputs of the screening scripts.
usage: table_s14.py <folder with capture_equal_cost.csv, capture_equal_receptors.csv, national_vs_within_city.csv, exposed_buildings_features.parquet> <out.md>"""
import sys
from screen_lib import *
O2,OUT=sys.argv[1:3]; O2=O2.rstrip('/')+'/'
def tri(v): return ' / '.join(f'{x:.0f}' for x in v)
def md(h,rows): return '\n'.join(['| '+' | '.join(h)+' |','|'+'---|'*len(h)]+['| '+' | '.join(r)+' |' for r in rows])
R=pd.read_csv(O2+'capture_equal_cost.csv'); P=pd.read_csv(O2+'capture_equal_receptors.csv'); out=[]
NAME={'national model, share':'National model, share at or above the threshold','traffic density':'Traffic density','road density':'Road density','population density':'Population density'}
def get(unit,t,rule,cost,q=.3): return [R[(R.unit==unit)&(R.threshold==t)&(R.alloc==a)&(R.rule==rule)&(R.cost==cost)&np.isclose(R.q,q)].captured.item() for a in AL]
# a: thresholds
rows=[[l]+[tri(get(u,t,n,'pop')) for t in T for u in ('municipality','small area')] for n,l in NAME.items()]
out.append('**Table S14a.** Capture rates (%, D / D1 / D2) at ≥55, ≥60, and ≥65 dB when areas covering 30% of residents are selected. The national model is ranked by its share at the same threshold.\n\n'+md(['Ranking indicator']+[f'≥{t} dB: {u}' for t in T for u in ('municipalities','small areas')],rows))
# b: other rankings and equal receivers
rows=[]
for n,l in (('national model, share','National model, share at ≥60 dB'),('national model, number','National model, number of residents at ≥60 dB'),('national model, number per building','National model, number at ≥60 dB per residential building'),
            ('traffic density','Traffic density'),('population density','Population density'),('population','Population'),('population per building','Population per residential building'),('facade model, share','Facade model, share at ≥60 dB (direct selection)')):
    rec=[P[(P.unit=='small area')&(P.alloc==a)&(P.rule==n)&np.isclose(P.q,.3)].captured for a in AL]
    rows.append([l,tri(get('small area',60,n,'pop')),tri(get('small area',60,n,'nb')),tri([r.item() for r in rec]) if len(rec[0]) else '–',tri(get('municipality',60,n,'pop')),tri(get('municipality',60,n,'nb'))])
out.append('**Table S14b.** Capture rates (%, D / D1 / D2) at ≥60 dB under other rankings and with equal numbers of facade receivers (selection of 30%).\n\n'+md(['Ranking','Small areas: 30% of residents','Small areas: 30% of buildings','Small areas: 30% of facade receivers','Municipalities: 30% of residents','Municipalities: 30% of buildings'],rows)+
           '\n\nNote: In the direct selection by the facade model, each allocation is ranked by its own share.')
# c: geographic scope
V=pd.read_csv(O2+'national_vs_within_city.csv'); CL={'all':'All 194 cities','1 Tokyo23+Osaka':'Tokyo (23 wards) and Osaka','2 >=500k':'Other cities with ≥500,000 residents','3 200-500k':'200,000–500,000 residents','4 <200k':'<200,000 residents'}; rows=[]
for n,l in (('national model, share','National model'),('traffic density','Traffic density'),('population density','Population density')):
    for rk,rl in (('national','Common across the 194 cities'),('within city','Within each city')):
        for c,cl in CL.items():
            r=V[(V.cost=='pop')&(V.rule==n)&(V.ranking==rk)&(V.cl==c)].iloc[0]; rows.append([l,rl,cl,f'{r["pop"]:.0f}',f'{r.bld:.0f}',tri([r.D,r.D1,r.D2]),' / '.join(f'{r[k]/100:.2f}' for k in ('n_D','n_D1','n_D2'))])
out.append('**Table S14c.** Geographic scope of the ranking: small areas covering 30% of residents selected from a common ranking across the 194 cities or within each city (≥60 dB).\n\n'+md(['Ranking indicator','Scope of the ranking','City-size group','Residents selected (%)','Buildings selected (%)','Capture rate (%, D / D1 / D2)','Residents at ≥60 dB captured (million, D / D1 / D2)'],rows))
# d: residents not selected (national model, common ranking, 30% of residents; D)
o=order(D,keys(D,60)['national model, share']); m=np.cumsum(D['pop'].values[o])/D['pop'].sum()<=.3; sel=np.zeros(len(D),bool); sel[o[m]]=True; D['sel']=sel
E=pd.read_parquet(O2+'exposed_buildings_features.parquet'); E=E.dropna(subset=['sel']); E['sel']=E.sel.astype(bool); rows=[]
def w(e,x): return f'{100*np.average(np.asarray(x),weights=e["pop"].values):.0f}'
items=[('Within 20 m of the centerline of the nearest census road',lambda e:e.dist<=20),('20–50 m',lambda e:(e.dist>20)&(e.dist<=50)),('Beyond 50 m',lambda e:e.dist>50),('Level at the most exposed facade 60–63 dB',lambda e:e['max']<63),('63–65 dB',lambda e:(e['max']>=63)&(e['max']<65)),('65 dB or higher',lambda e:e['max']>=65),
       ('Nearest census road with 20,000 or more vehicles per day',lambda e:e.vol>=20000),('In apartment buildings',lambda e:e.apt),('Small area with a national-model share of 0',lambda e:e.p60==0),(None,None)]
cut=D.p60[sel].min(); items[-1]=(f'Small area with a national-model share above 0 and below the selection cutoff ({100*cut:.1f}%)',lambda e:(e.p60>0)&(e.p60<cut)); print('cutoff',cut)
A,Bm=E[E.sel],E[~E.sel]; rows.append(['Residents at ≥60 dB under D (million)',f'{A["pop"].sum()/1e6:.2f}',f'{Bm["pop"].sum()/1e6:.2f}'])
for l,f in items: rows.append([l+' (%)',w(A,f(A)),w(Bm,f(Bm))])
x=D[~D.sel&(D.bpop>0)]; s=np.sort(x.D_60.values)[::-1]; half=100*(np.cumsum(s)<=s.sum()/2).mean()
out.append('**Table S14d.** Residents at ≥60 dB under D in selected and unselected small areas (national model, common ranking across the 194 cities, 30% of residents).\n\n'+md(['Characteristic','Selected small areas','Unselected small areas'],rows)+
           f'\n\nNote: Percentages are shares of the residents at ≥60 dB in each column. Half of the residents at ≥60 dB in unselected small areas lived in {half:.1f}% of these areas ({len(x):,} unselected small areas with residential buildings).')
# e: capture by land area of the small area and city size
sz=D.groupby('city')['pop'].transform('sum'); D['cl']=np.where(D.city.isin(['tokyo23','osaka']),'1 Tokyo23+Osaka',np.where(sz>=5e5,'2 >=500k',np.where(sz>=2e5,'3 200-500k','4 <200k')))
c=D['pop'].values[o].astype(float); s0=np.cumsum(c)-c; wgt=np.empty(len(D)); wgt[o]=np.clip((.3*c.sum()-s0)/np.where(c>0,c,1),0,1); D['aq']=pd.qcut(D.km2,4,labels=False); qs=D.km2.quantile([.25,.5,.75]).values; rows=[]
for cl in sorted(D.cl.unique()):
    g=D[D.cl==cl]; rows.append([CL[cl]]+[f'{100*(wgt[g.index]*g.D_60)[g.aq==q].sum()/g.D_60[g.aq==q].sum():.0f}' for q in range(4)])
out.append('**Table S14e.** Capture rate (%) under D by quartile of the land area of small areas and by city-size group (national model, common ranking, 30% of residents).\n\n'+md(['City-size group',f'Q1 (<{qs[0]:.2f} km²)',f'Q2 ({qs[0]:.2f}–{qs[1]:.2f} km²)',f'Q3 ({qs[1]:.2f}–{qs[2]:.2f} km²)',f'Q4 (≥{qs[2]:.2f} km²)'],rows)+'\n\nNote: Quartiles were defined over all 52,823 small areas.')
open(OUT,'w').write('\n\n'.join(out)+'\n'); print(open(OUT).read())
