"""Export the Higashinari street block (same block as Fig. 4a) for the 3D figure: buildings, facade receptor bands (screened Lnight), census roads."""
import os
import pandas as pd, numpy as np, shapely, pyproj, geopandas as gpd, json
X0,X1,Y0,Y1=549000,549300,3836130,3836370; CX,CY=(X0+X1)/2,(Y0+Y1)/2
tr=pyproj.Transformer.from_crs(6668,6690,always_xy=True)
B=pd.read_parquet('in_block.parquet')
g=shapely.from_wkb(B.wkb.values); g=shapely.transform(g,lambda c: np.c_[tr.transform(c[:,0],c[:,1])]); g=shapely.make_valid(g)
hb=B.height.where(B.height>0).fillna(B.storeys.where(B.storeys<200)*3.0).fillna(7.0).clip(lower=2.5).values
c=shapely.centroid(g); inb=(shapely.get_x(c)>=X0)&(shapely.get_x(c)<=X1)&(shapely.get_y(c)>=Y0)&(shapely.get_y(c)<=Y1)&(shapely.area(g)>=10)
R=pd.read_parquet('out_block_rec.parquet')
resg=set(R.gid)
blds=[]
for gg,h,gid_ in zip(g[inb],hb[inb],B.gid.values[inb]):
    for p in getattr(gg,'geoms',[gg]):
        if p.geom_type!='Polygon' or p.area<5: continue
        p=shapely.geometry.polygon.orient(p.simplify(0.2),1.0)
        blds.append({'h':round(float(h),2),'res':gid_ in resg,'o':[[round(x-CX,2),round(y-CY,2)] for x,y in list(p.exterior.coords)[:-1]],
                     'i':[[[round(x-CX,2),round(y-CY,2)] for x,y in list(r.coords)[:-1]] for r in p.interiors]})
HS=[1.5,4.0,7.5,10.5,13.5,18.0,25.5,36.0,50.0]
R=R[R.gid.isin(set(B.gid.values[inb]))]
bands=[]
for r in R.itertuples():
    hr=np.minimum(HS,r.cap); L=np.array([getattr(r,f'L1_h{j}') for j in range(9)]); L0=np.array([getattr(r,f'L0_h{j}') for j in range(9)])
    u,ix=np.unique(np.round(hr,3),return_index=True)
    edges=np.r_[0,(u[1:]+u[:-1])/2,r.hb]
    dx,dy=r.sx1-r.sx0,r.sy1-r.sy0; l=np.hypot(dx,dy); nx,ny=dy/l,-dx/l
    for k in range(len(u)):
        if edges[k+1]<=edges[k]: continue
        bands.append([round(r.sx0-CX+nx*0.12,2),round(r.sy0-CY+ny*0.12,2),round(r.sx1-CX+nx*0.12,2),round(r.sy1-CY+ny*0.12,2),round(float(edges[k]),2),round(float(edges[k+1]),2),round(float(L[ix[k]]),1),round(float(L0[ix[k]]),1)])
K=gpd.read_parquet(os.path.expanduser('~/plateau/src/osaka_sections.parquet')); box=shapely.box(X0,Y0,X1,Y1)
k=K[K.intersects(box.buffer(30))]
roads=[]
for geom,w in zip(k.geometry,k.carw):
    p=shapely.intersection(geom.buffer(w/2,cap_style=2),box)
    for q in getattr(p,'geoms',[p]):
        if q.geom_type=='Polygon' and not q.is_empty: roads.append([[round(x-CX,2),round(y-CY,2)] for x,y in list(q.exterior.coords)[:-1]])
json.dump({'W':X1-X0,'H':Y1-Y0,'b':blds,'f':bands,'r':roads},open('scene.json','w'))
print(len(blds),'buildings',len(bands),'bands',len(roads),'road polys', 'res bld', sum(b['res'] for b in blds))
print('L1 band range',min(b[6] for b in bands),max(b[6] for b in bands))
