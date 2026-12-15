"""Night-time traffic profile: out-of-prefecture check (checks the use of the Osaka shares for the whole country).
For each prefecture, 22-06 sound energy at its 24-h count sections estimated as (24h-12h volume) x mean hourly share, with the share
taken from (a) Osaka only, (b) all other prefectures pooled, (c) other prefectures of the same regional block, and compared with the observed
hourly counts. Error per section = 10log10(estimated/observed), vehicle weights from ASJ coefficients (speed cancels)."""
import pandas as pd, numpy as np, glob, os, sys
D=sys.argv[1]; OUT=sys.argv[2]
REG={**{p:'HT' for p in ['01','02','03','04','05','06','07']},**{p:'KT' for p in ['08','09','10','11','12','13','14']},**{p:'CB' for p in ['15','16','17','18','19','20','21','22','23']},
     **{p:'KK' for p in ['24','25','26','27','28','29','30']},**{p:'CS' for p in ['31','32','33','34','35','36','37','38','39']},**{p:'KO' for p in ['40','41','42','43','44','45','46','47']}}
fr=[]
for f in sorted(glob.glob(f'{D}/zkn/zkntrf*.csv')):
    h=pd.read_csv(f,dtype=str); h['pref']=os.path.basename(f)[6:8]; fr.append(h)
h=pd.concat(fr,ignore_index=True); hc=list(h.columns); hrs=hc[11:35]; hnum=[(7+i)%24 for i in range(24)]
NI=[hrs[hnum.index(x)] for x in [22,23,0,1,2,3,4,5]]; N12=[hrs[i] for i in range(24) if hnum[i]>=19 or hnum[i]<7]
for x in hrs: h[x]=pd.to_numeric(h[x],errors='coerce')
o=h[(h[hc[4]]=='1')&(h[hc[6]].str.strip()=='2')].dropna(subset=hrs).copy(); o['grp']=np.where(o[hc[2]].str.strip().isin(['1','2']),'mw','gen')
o['sec']=o.pref+'_'+o[hc[0]]+'_'+o[hc[1]]; o['veh']=o[hc[10]].str.strip(); o['n12']=o[N12].sum(1); o['night']=o[NI].sum(1)
o=o[o.veh.isin(['1','2'])]
W={('gen','1'):1,('gen','2'):10**((88.8-82.3)/10),('mw','1'):1,('mw','2'):10**((53.2-45.8)/10)}
o['w']=[W[(g,v)] for g,v in zip(o.grp,o.veh)]
def prof(d): return {(g,v):(x[NI].to_numpy().sum(0)/x[N12].to_numpy().sum()).mean() for (g,v),x in d.groupby(['grp','veh'])}
def err(d,p):
    est=(d.w*d.n12*[p[(g,v)] for g,v in zip(d.grp,d.veh)]).groupby(d.sec).sum(); obs=(d.w*d.night/8).groupby(d.sec).sum()
    e=10*np.log10(est/obs); return e[np.isfinite(e)]
pO=prof(o[o.pref=='27']); rows=[]; allE=[]
for pc,d in o.groupby('pref'):
    rest=o[o.pref!=pc]; blk=rest[rest.pref.map(REG)==REG[pc]]
    for lab,p in (('osaka',pO),('national_lopo',prof(rest)),('block_lopo',prof(blk)),('block_in',prof(o[o.pref.map(REG)==REG[pc]]))):
        e=err(d,p); allE.append(pd.DataFrame({'pref':pc,'scheme':lab,'grp':d.groupby('sec').grp.first().reindex(e.index).values,'err':e.values}))
E=pd.concat(allE); E.to_csv(f'{OUT}/profile_lopo_sections.csv',index=False)
S=E.groupby(['scheme']).err.agg(n='size',median='median',mae=lambda x:x.abs().mean(),sd='std').round(3); print(S)
P=E.groupby(['scheme','pref']).err.median().unstack(0); print('prefectures with |median error|>1 dB:',(P.abs()>1).sum().to_dict()); print('range of prefecture medians'); print(P.agg(['min','max']).round(2))
print(E.groupby(['scheme','grp']).err.agg(['size','median',lambda x:x.abs().mean()]).round(3))
P.round(3).to_csv(f'{OUT}/profile_lopo_by_pref.csv'); S.to_csv(f'{OUT}/profile_lopo_summary.csv')
