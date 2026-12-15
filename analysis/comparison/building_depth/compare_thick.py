"""Thin-screen (main) vs thick-building diffraction: building-level Lnight at the most exposed facade (4 m), population-weighted.
usage: compare_thick.py <out csv> city..."""
import sys, glob, os, numpy as np, pandas as pd
OUT=sys.argv[1]; rows=[]; allv=[]
for c in sys.argv[2:]:
    th=pd.concat([pd.read_parquet(f) for f in glob.glob(os.path.expanduser(f'~/plateau/work/{c}/tiles/*_fac.parquet'))]).drop_duplicates('gid')
    tk=pd.concat([pd.read_parquet(f) for f in glob.glob(os.path.expanduser(f'~/stepwise/thick/work/{c}/*_fac.parquet'))]).drop_duplicates('gid')
    b=pd.read_parquet(os.path.expanduser(f'~/plateau/alloc/{c}_bldgA.parquet'),columns=['gid','pop','rec']); b=b[(b.rec==1)&(b['pop']>0)]
    m=b.merge(th[['gid','max1_h1','max0_h1']],on='gid').merge(tk[['gid','max1_h1','max0_h1']],on='gid',suffixes=('_thin','_thick'))
    m['d']=m.max1_h1_thick-m.max1_h1_thin; allv.append(m.assign(city=c))
    w=m['pop']; r={'city':c,'buildings':len(m),'pop':w.sum(),'mean_diff':np.average(m.d,weights=w),'p05':m.d.quantile(.05),'p95':m.d.quantile(.95),
       'share_changed_0.5dB':np.average(m.d.abs()>=0.5,weights=w)*100,'max0_identical':bool(np.allclose(m.max0_h1_thin,m.max0_h1_thick,equal_nan=True))}
    for t in (55,60,65): r[f'thin_p{t}']=np.average(m.max1_h1_thin>=t,weights=w)*100; r[f'thick_p{t}']=np.average(m.max1_h1_thick>=t,weights=w)*100
    rows.append(r)
A=pd.concat(allv); w=A['pop']; r={'city':'all','buildings':len(A),'pop':w.sum(),'mean_diff':np.average(A.d,weights=w),'p05':A.d.quantile(.05),'p95':A.d.quantile(.95),
   'share_changed_0.5dB':np.average(A.d.abs()>=0.5,weights=w)*100,'max0_identical':all(x['max0_identical'] for x in rows)}
for t in (55,60,65): r[f'thin_p{t}']=np.average(A.max1_h1_thin>=t,weights=w)*100; r[f'thick_p{t}']=np.average(A.max1_h1_thick>=t,weights=w)*100
rows.append(r); R=pd.DataFrame(rows); R.to_csv(OUT,index=False); print(R.round(3).to_string())
