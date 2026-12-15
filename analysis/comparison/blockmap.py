import os
import pandas as pd, numpy as np, geopandas as gpd, shapely, pyproj, sys, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
sys.path.insert(0,os.path.expanduser('~/plateau/code')); import cityinfo
RAMP=['#e4e2dc','#fde0c5','#f7b27f','#ec7c45','#c94f22','#7d2a10']; EDG=[-1,45,50,55,60,65,200]
def col(L): return np.array(RAMP)[np.clip(np.searchsorted(EDG,np.nan_to_num(L,nan=40),side='right')-1,0,5)]
_cache={}
def load(city):
    if city in _cache: return _cache[city]
    ep=cityinfo.info(city)[2]; tr=pyproj.Transformer.from_crs(6668,ep,always_xy=True)
    A=pd.read_parquet(os.path.expanduser(f'~/plateau/alloc/{city}_bldgA.parquet'),columns=['gid','wkb','lon','lat','rec'])
    B=pd.read_parquet(f'decomp/{city}_bld.parquet'); R=pd.read_parquet(f'decomp/{city}_rec.parquet'); K=gpd.read_parquet(os.path.expanduser(f'~/plateau/src/{city}_sections.parquet'))
    _cache[city]=(A,B,R,K,tr); return _cache[city]
def draw(ax,city,x0,y0,W,Hh,mode):
    A,B,R,K,tr=load(city); x1,y1=x0+W,y0+Hh
    lon0,lat0=tr.transform(x0-50,y0-50,direction='INVERSE'); lon1,lat1=tr.transform(x1+50,y1+50,direction='INVERSE')
    a=A[(A.lon>=lon0)&(A.lon<=lon1)&(A.lat>=lat0)&(A.lat<=lat1)]
    g=shapely.transform(shapely.from_wkb(a.wkb.values),lambda c: np.c_[tr.transform(c[:,0],c[:,1])])
    lv=a[['gid']].merge(B[['gid','max0_h1','max1_h1','pop']],on='gid',how='left')
    polys=[];fc=[]
    for gg,isres,l0,l1 in zip(g,lv['pop'].notna().values,lv.max0_h1.values,lv.max1_h1.values):
        for p in getattr(gg,'geoms',[gg]):
            if p.geom_type!='Polygon': continue
            polys.append(np.asarray(p.exterior.coords))
            if mode=='A' or not isres: fc.append('#ffffff' if mode=='A' else '#b3b2ad')
            else: fc.append(col(l0 if mode=='C' else l1))
    ax.add_collection(PolyCollection(polys,facecolors=fc,edgecolors='#8a8984',linewidths=0.25,zorder=2))
    k=K[K.intersects(shapely.box(x0-100,y0-100,x1+100,y1+100))]
    for gg in k.geometry:
        for ln in getattr(gg,'geoms',[gg]): xy=np.asarray(ln.coords); ax.plot(xy[:,0],xy[:,1],color='#3b3a37',lw=2.2,solid_capstyle='butt',zorder=1)
    if mode=='A':
        r=R[(R.xc>=x0)&(R.xc<=x1)&(R.yc>=y0)&(R.yc<=y1)]
        ax.scatter(r.xc,r.yc,s=9,c=col(r.LA),edgecolors='#3b3a37',linewidths=0.3,zorder=3)
    ax.set_xlim(x0,x1); ax.set_ylim(y0,y1); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color('#b8b7b2'); s.set_linewidth(.5)
if __name__=='__main__':
    city=sys.argv[1]; cands=[tuple(map(int,c.split(','))) for c in sys.argv[2:]]
    fig,axs=plt.subplots(len(cands),3,figsize=(9,3*len(cands)),dpi=80)
    for i,(ix,iy) in enumerate(cands):
        for j,m in enumerate('ACD'): draw(axs[i,j],city,ix*300,iy*300,300,300,m)
        axs[i,0].set_title(f'{ix},{iy}',fontsize=8)
    fig.tight_layout(); fig.savefig(f'fig/cand_{city}.png')
