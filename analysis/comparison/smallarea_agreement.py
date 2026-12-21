"""Agreement of exposed shares within the same small areas (194 cities).
MAD = sum_i N_i |pA_i - pD_i| / sum_i N_i, compared with the absolute difference of the pooled shares.
Random-placement noise of the national model: within each small area the national receivers are split at random into two halves
(10 repetitions); E|p_full - p_true| is approximated by E|p_half1 - p_half2| / 2 (population-weighted).
usage: smallarea_agreement.py <out dir>"""
import pandas as pd, numpy as np, glob, os, sys
OUT=sys.argv[1]; os.makedirs(OUT,exist_ok=True)
U=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str})
main=set(U[U.main].city.astype(str))
S=pd.read_csv(os.path.expanduser('~/plateau/cmpAll/smallarea_values.csv'),dtype={'KEY_CODE':str,'city':str}); S=S[S.city.isin(main)]
W=S.pivot_table(index=['city','KEY_CODE'],columns='variant',values=['p55','p60','p65','pop']); 
pop=W[('pop','national')]
# national receivers: split-half noise
rng=np.random.default_rng(20261221); noise={t:[] for t in (55,60,65)}; keys=[]
for f in sorted(glob.glob(os.path.expanduser('~/stepwise/decomp/*_rec.parquet'))):
    c=os.path.basename(f)[:-12]
    if c not in main: continue
    R=pd.read_parquet(f,columns=['KEY_CODE','w','LA']); R['LA']=R.LA.fillna(0)
    res={t:np.zeros(len(R.KEY_CODE.unique())) for t in (55,60,65)}
    g=R.groupby('KEY_CODE'); codes=list(g.groups.keys())
    for rep in range(10):
        h=rng.integers(0,2,len(R)); R['h']=h
        for t in (55,60,65):
            R['e']=(R.LA>=t)*R.w
            a=R.groupby(['KEY_CODE','h']).agg(e=('e','sum'),w=('w','sum')).unstack('h')
            p=(a['e']/a['w']); d=(p[0]-p[1]).abs().reindex(codes)   # areas with a single receiver: NaN (no split possible)
            res[t]+=d.values/10
    for t in (55,60,65): noise[t].append(pd.Series(res[t],index=pd.MultiIndex.from_product([[c],codes])))
rows=[]
for minpop in (0,500,1000):
    m=pop>=minpop if minpop else pop>0
    for t in (55,60,65):
        a=W[(f'p{t}','national')][m]; out={}
        for v in ('facade','facade_floor'):
            d=W[(f'p{t}',v)][m]; n=pop[m]
            out[v]=( (n*(a-d).abs()).sum()/n.sum()*100, abs((n*a).sum()-(n*d).sum())/n.sum()*100 )
        nz=pd.concat(noise[t]).reindex(a.index); nn=pop[m]; ok=nz.notna()
        rows.append({'min_pop':minpop,'threshold':t,'n_areas':int(m.sum()),'pop_M':pop[m].sum()/1e6,
                     'MAD_D':out['facade'][0],'pooled_absdiff_D':out['facade'][1],'MAD_F':out['facade_floor'][0],'pooled_absdiff_F':out['facade_floor'][1],
                     'noise_A':(nn[ok]*nz[ok]).sum()/nn[ok].sum()/2*100,'noise_cover':nn[ok].sum()/nn.sum()})
T=pd.DataFrame(rows); T.to_csv(f'{OUT}/smallarea_mad.csv',index=False); pd.set_option('display.width',250); print(T.round(2).to_string())
