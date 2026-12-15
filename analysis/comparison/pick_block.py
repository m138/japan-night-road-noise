import os
import pandas as pd, numpy as np, sys
city=sys.argv[1]; W=300.0
B=pd.read_parquet(f'decomp/{city}_bld.parquet'); R=pd.read_parquet(f'decomp/{city}_rec.parquet')
S=pd.read_parquet(os.path.expanduser(f'~/plateau/src/{city}_sources.parquet'))
for D,x,y in ((B,'xc','yc'),(R,'xc','yc'),(S,'x','y')): D['ix']=np.floor(D[x]/W).astype(int); D['iy']=np.floor(D[y]/W).astype(int)
g=B.groupby(['ix','iy']).agg(nb=('gid','size'),pop=('pop','sum'),d60=('max1_h1',lambda s:(s>=60).mean()),c60=('max0_h1',lambda s:(s>=60).mean()),dmax=('max1_h1','max'))
r=R.assign(a60=R.LA>=60).groupby(['ix','iy']).agg(nr=('w','size'),a60=('a60','mean'))
s=S[S.hs==0].groupby(['ix','iy']).size().rename('ns')
G=g.join(r).join(s).fillna(0)
G=G[(G.nb>=150)&(G.ns>=30)&(G.d60.between(.08,.3))&(G.a60.between(.08,.4))&(G.nr>=60)]
G['score']=G.nb*(1-abs(G.d60-.15))
print(G.sort_values('score',ascending=False).head(12).round(2))
