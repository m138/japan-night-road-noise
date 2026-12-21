"""Facade nighttime road noise with PLATEAU building screening, written per receiver (same sources as the national run nat_main).
Same calculation as facade/shieldA.py at a height of 4 m, but the output keeps every receiver (gid, wall length it represents, level without
and with screening) instead of the building maximum: receptors on every facade of the receptor buildings (edge midpoints every ~10 m,
0.3 m outside the wall), 9 receptor heights (capped at building height - 1.5 m, not below 4 m), point sources every 10 m,
LA = LWA - 8 - 20 log r (no ground or air absorption, as in the national model), screening by the top edge of any building crossed by
the source-receptor line with the ASJ RTN-Model 2018 diffraction correction (largest single building, at most 20 dB).
Only buildings flagged rec=1 get receptors; all buildings (>= 10 m2) act as obstacles.
usage: shieldD.py city tile_bldg.parquet sources.parquet out_prefix lon0 lon1 lat0 lat1"""
import pandas as pd, numpy as np, shapely, sys, time, pyproj
from scipy.spatial import cKDTree
city,BF,SF,OUTP=sys.argv[1:5]; CORE=[float(v) for v in sys.argv[5:9]]
HS=[4.0]; CUT=200.0; CAP=20.0
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import cityinfo; EPSG=cityinfo.info(city)[2]
B=pd.read_parquet(BF); tr=pyproj.Transformer.from_crs(6668,EPSG,always_xy=True)
g=shapely.from_wkb(B.wkb.values); g=shapely.transform(g,lambda c: np.c_[tr.transform(c[:,0],c[:,1])]); g=shapely.make_valid(g)
hb=B.height.where(B.height>0).fillna(B.storeys.where(B.storeys<200)*3.0).fillna(7.0).clip(lower=2.5).values
ok=shapely.area(g)>=10; g=g[ok]; hb=hb[ok]; gid=B.gid.values[ok]; isrec=B.rec.values[ok].astype(bool)
cen=shapely.centroid(g); cx,cy=shapely.get_x(cen),shapely.get_y(cen); lon_,lat_=tr.transform(cx,cy,direction='INVERSE')
core=isrec&(lon_>=CORE[0])&(lon_<CORE[1])&(lat_>=CORE[2])&(lat_<CORE[3]); print('buildings',len(g),'receptor buildings',int(core.sum()),flush=True)
def write_empty():
    pd.DataFrame({'gid':gid[core],'len':np.float32(10.0),'L0':np.float32(40.0),'L1':np.float32(40.0)}).to_parquet(OUTP+'_rec.parquet')
if core.sum()==0: pd.DataFrame({'gid':[]}).to_parquet(OUTP+'_rec.parquet'); (sys.stdout.flush(), os._exit(0))
P=pd.read_parquet(SF); x0,y0=cx[core].min()-CUT-5,cy[core].min()-CUT-5; x1,y1=cx[core].max()+CUT+5,cy[core].max()+CUT+5
P=P[(P.x>=x0-150)&(P.x<=x1+150)&(P.y>=y0-150)&(P.y<=y1+150)]
sx,sy,sw,sh,stn=P.x.values,P.y.values,P.w.values,P.hs.values.astype(float),P.tun.values.astype(bool); print('sources',len(sx),flush=True)
if len(sx)==0: write_empty(); print('no sources; done'); (sys.stdout.flush(), os._exit(0))
gs=shapely.simplify(g,0.7); rx=[];ry=[];rb=[];rl=[]
for i in np.where(core)[0]:
    p=gs[i]
    for poly in getattr(p,'geoms',[p]):
        if poly.geom_type!='Polygon' or poly.is_empty: continue
        c=np.asarray(shapely.geometry.polygon.orient(poly,1.0).exterior.coords); a=c[:-1]; e=c[1:]-a; L=np.hypot(e[:,0],e[:,1])
        for (ax,ay),(ex,ey),l in zip(a,e,L):
            if l<2.0: continue
            k=max(1,int(round(l/10.0))); nx,ny=ey/l,-ex/l
            for t in (np.arange(k)+0.5)/k: rx.append(ax+ex*t+nx*0.3); ry.append(ay+ey*t+ny*0.3); rb.append(i); rl.append(l/k)
rx=np.array(rx);ry=np.array(ry);rb=np.array(rb,dtype=int); rl=np.array(rl,dtype=np.float32); print('receptors',len(rx),flush=True)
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
        a=np.clip(((cx[bj]-sx[si[q]])*(-dx[q])+(cy[bj]-sy[si[q]])*(-dy[q]))/d[q],1.0,np.maximum(d[q]-0.5,1.0)); h=hb[bj]; hs=sh[si[q]]
    tun=stn[si]
    for j,H in enumerate(HS):
        HR=np.minimum(H,capr[ri]); e=sw[si]/(d*d+(HR-sh[si])**2); np.add.at(E0[j],ri,e); att=np.zeros(len(ri))
        if len(q):
            HQ=HR[q]; delta=np.hypot(a,h-hs)+np.hypot(d[q]-a,h-HQ)-np.hypot(d[q],HQ-hs); delta=np.where(h>hs+(HQ-hs)*a/d[q],delta,-1.0)
            np.maximum.at(att,q,dif(delta))
        e1=e*10**(-att/10); np.add.at(E1[j],ri,e1)
    if (i0//CH)%25==0: print(i0,len(rx),'rays',nray,round(time.time()-t0),'s',flush=True)
L=lambda E: np.clip(10*np.log10(np.maximum(E,1e-30)),40,None)
R=pd.DataFrame({'gid':gid[rb],'len':rl,'L0':L(E0[0]).astype('float32'),'L1':L(E1[0]).astype('float32')})
R.to_parquet(OUTP+'_rec.parquet'); print('done',round(time.time()-t0),'s rays',nray,flush=True)
sys.stdout.flush(); os._exit(0)
