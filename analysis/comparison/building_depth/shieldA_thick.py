"""Thick-building sensitivity variant: path over the entry and exit edges of each crossed footprint instead of a thin screen at its centroid.
Facade nighttime road noise with PLATEAU building screening, for the facade check of the paper (same sources as the national run nat_main).
Adapted from the companion facade model (shieldH7.py): receptors on every facade of the receptor buildings (edge midpoints every ~10 m,
0.3 m outside the wall), 9 receptor heights (capped at building height - 1.5 m, not below 4 m), point sources every 10 m,
LA = LWA - 8 - 20 log r (no ground or air absorption, as in the national model), screening by the top edge of any building crossed by
the source-receptor line with the ASJ RTN-Model 2018 diffraction correction (largest single building, at most 20 dB).
Only buildings flagged rec=1 get receptors; all buildings (>= 10 m2) act as obstacles.
usage: shieldA.py city tile_bldg.parquet sources.parquet out_prefix lon0 lon1 lat0 lat1"""
import pandas as pd, numpy as np, shapely, sys, time, pyproj
from scipy.spatial import cKDTree
city,BF,SF,OUTP=sys.argv[1:5]; CORE=[float(v) for v in sys.argv[5:9]]
HS=[1.5,4.0,7.5,10.5,13.5,18.0,25.5,36.0,50.0]; CUT=200.0; CAP=20.0
import os; sys.path.insert(0,os.path.expanduser('~/plateau/code')); import cityinfo; EPSG=cityinfo.info(city)[2]
B=pd.read_parquet(BF); tr=pyproj.Transformer.from_crs(6668,EPSG,always_xy=True)
g=shapely.from_wkb(B.wkb.values); g=shapely.transform(g,lambda c: np.c_[tr.transform(c[:,0],c[:,1])]); g=shapely.make_valid(g)
hb=B.height.where(B.height>0).fillna(B.storeys.where(B.storeys<200)*3.0).fillna(7.0).clip(lower=2.5).values
ok=shapely.area(g)>=10; g=g[ok]; hb=hb[ok]; gid=B.gid.values[ok]; isrec=B.rec.values[ok].astype(bool)
cen=shapely.centroid(g); cx,cy=shapely.get_x(cen),shapely.get_y(cen); lon_,lat_=tr.transform(cx,cy,direction='INVERSE')
core=isrec&(lon_>=CORE[0])&(lon_<CORE[1])&(lat_>=CORE[2])&(lat_<CORE[3]); print('buildings',len(g),'receptor buildings',int(core.sum()),flush=True)
def write_empty():
    OUT=pd.DataFrame({'gid':gid[core]})
    for j in range(len(HS)):
        for c in ('max0','max1'): OUT[f'{c}_h{j}']=np.float32(40.0)
    OUT['min1_h1']=np.float32(40.0); OUT['max1nt_h1']=np.float32(40.0); OUT['nrec']=0; OUT.to_parquet(OUTP+'_fac.parquet')
if core.sum()==0: pd.DataFrame({'gid':[]}).to_parquet(OUTP+'_fac.parquet'); sys.exit(0)
P=pd.read_parquet(SF); x0,y0=cx[core].min()-CUT-5,cy[core].min()-CUT-5; x1,y1=cx[core].max()+CUT+5,cy[core].max()+CUT+5
P=P[(P.x>=x0-150)&(P.x<=x1+150)&(P.y>=y0-150)&(P.y<=y1+150)]
sx,sy,sw,sh,stn=P.x.values,P.y.values,P.w.values,P.hs.values.astype(float),P.tun.values.astype(bool); print('sources',len(sx),flush=True)
if len(sx)==0: write_empty(); print('no sources; done'); sys.exit(0)
gs=shapely.simplify(g,0.7); rx=[];ry=[];rb=[]
for i in np.where(core)[0]:
    p=gs[i]
    for poly in getattr(p,'geoms',[p]):
        if poly.geom_type!='Polygon' or poly.is_empty: continue
        c=np.asarray(shapely.geometry.polygon.orient(poly,1.0).exterior.coords); a=c[:-1]; e=c[1:]-a; L=np.hypot(e[:,0],e[:,1])
        for (ax,ay),(ex,ey),l in zip(a,e,L):
            if l<2.0: continue
            k=max(1,int(round(l/10.0))); nx,ny=ey/l,-ex/l
            for t in (np.arange(k)+0.5)/k: rx.append(ax+ex*t+nx*0.3); ry.append(ay+ey*t+ny*0.3); rb.append(i)
rx=np.array(rx);ry=np.array(ry);rb=np.array(rb,dtype=int); print('receptors',len(rx),flush=True)
tree=shapely.STRtree(g); shapely.prepare(g); _b=shapely.bounds(g); BCX=(_b[:,0]+_b[:,2])/2; BCY=(_b[:,1]+_b[:,3])/2; BR2=(np.hypot(_b[:,2]-_b[:,0],_b[:,3]-_b[:,1])/2+1e-3)**2; st=cKDTree(np.c_[sx,sy]); NH=len(HS); E0=np.zeros((NH,len(rx))); E1=np.zeros((NH,len(rx))); E1t=np.zeros(len(rx))
capr=np.maximum(hb[rb]-1.5,4.0); t0=time.time(); nray=0
def dif(delta):
    out=np.zeros(len(delta)); m=delta>=1; out[m]=20+10*np.log10(delta[m]); m2=(delta>=0)&(delta<1); out[m2]=5+17.0*np.arcsinh(delta[m2]**0.414)
    m3=(delta<0)&(delta>-0.073); out[m3]=np.minimum(5,np.maximum(0,5-17.0*np.arcsinh(np.abs(delta[m3])**0.414))); return np.minimum(out,CAP)
CH=4000
for i0 in range(0,len(rx),CH):
    nb=st.query_ball_point(np.c_[rx[i0:i0+CH],ry[i0:i0+CH]],CUT); ln=np.array([len(x) for x in nb])
    if ln.sum()==0: continue
    ri=np.repeat(np.arange(i0,min(i0+CH,len(rx))),ln); si=np.concatenate([np.asarray(x,dtype=int) for x in nb if len(x)])
    dx=sx[si]-rx[ri]; dy=sy[si]-ry[ri]; d=np.maximum(np.hypot(dx,dy),1.0); nray+=len(ri)
    lines=shapely.linestrings(np.stack([np.c_[sx[si],sy[si]],np.c_[rx[ri],ry[ri]]],axis=1)); q,bj=tree.query(lines)
    # conservative prefilter: keep a candidate only if the segment passes within the circle around the building's box (centre, half diagonal
    # + 1 mm); it never drops a pair that intersects, so the exact test below gives the same result as testing every bbox candidate
    X0=sx[si]; Y0=sy[si]; DX=rx[ri]-X0; DY=ry[ri]-Y0; L2=np.maximum(DX*DX+DY*DY,1e-12)
    px=BCX[bj]-X0[q]; py=BCY[bj]-Y0[q]; ux=DX[q]; uy=DY[q]; t=np.clip((px*ux+py*uy)/L2[q],0.0,1.0); px-=t*ux; py-=t*uy
    keep=px*px+py*py<=BR2[bj]; q,bj=q[keep],bj[keep]
    mm=shapely.intersects(g[bj],lines[q]); q,bj=q[mm],bj[mm]   # exact test on prepared footprints
    if len(q):
        # thick-building variant: entry (a1) and exit (a2) distances of the source-receptor line through the footprint
        inter=shapely.intersection(g[bj],lines[q]); co,ix=shapely.get_coordinates(inter,return_index=True)
        sxq=sx[si[q]]; syq=sy[si[q]]; ux=-dx[q]/d[q]; uy=-dy[q]/d[q]
        tt=(co[:,0]-sxq[ix])*ux[ix]+(co[:,1]-syq[ix])*uy[ix]
        a1=np.full(len(q),np.inf); np.minimum.at(a1,ix,tt); a2=np.full(len(q),-np.inf); np.maximum.at(a2,ix,tt)
        ac=((cx[bj]-sxq)*(-dx[q])+(cy[bj]-syq)*(-dy[q]))/d[q]; bad=~np.isfinite(a1); a1[bad]=ac[bad]; a2[bad]=ac[bad]
        dm=np.maximum(d[q]-0.1,1.0); a1=np.clip(a1,1.0,dm); a2=np.clip(np.maximum(a2,a1),1.0,dm)
        h=hb[bj]; hs=sh[si[q]]
    tun=stn[si]
    for j,H in enumerate(HS):
        HR=np.minimum(H,capr[ri]); e=sw[si]/(d*d+(HR-sh[si])**2); np.add.at(E0[j],ri,e); att=np.zeros(len(ri))
        if len(q):
            HQ=HR[q]; c0=np.hypot(d[q],HQ-hs); up1=h>hs+(HQ-hs)*a1/d[q]; up2=h>hs+(HQ-hs)*a2/d[q]
            dth=np.hypot(a1,h-hs)+(a2-a1)+np.hypot(d[q]-a2,h-HQ)-c0
            d1=np.hypot(a1,h-hs)+np.hypot(d[q]-a1,h-HQ)-c0; d2=np.hypot(a2,h-hs)+np.hypot(d[q]-a2,h-HQ)-c0
            delta=np.where(up1&up2,dth,np.where(up1,d1,np.where(up2,d2,-1.0)))
            np.maximum.at(att,q,dif(delta))
        e1=e*10**(-att/10); np.add.at(E1[j],ri,e1)
        if j==1 and tun.any(): np.add.at(E1t,ri,e1*tun)
    if (i0//CH)%25==0: print(i0,len(rx),'rays',nray,round(time.time()-t0),'s',flush=True)
L=lambda E: np.clip(10*np.log10(np.maximum(E,1e-30)),40,None)
R=pd.DataFrame({'b':rb});
for j in range(NH): R[f'max0_h{j}']=L(E0[j]); R[f'max1_h{j}']=L(E1[j])
R['min1_h1']=R['max1_h1']; R['max1nt_h1']=L(E1[1]-E1t)
agg={c:'max' for c in R.columns if c!='b'}; agg['min1_h1']='min'
O=R.groupby('b').agg(agg).astype('float32'); O['nrec']=R.groupby('b').size()
O.insert(0,'gid',gid[O.index.values]); O.reset_index(drop=True).to_parquet(OUTP+'_fac.parquet'); print('done',round(time.time()-t0),'s rays',nray,flush=True)
