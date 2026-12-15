"""Diffraction-cap sensitivity variant: 4 m only; screened level for diffraction caps of 10, 15, 20 (main) and 25 dB, and the share of
source-receptor paths whose attenuation reaches each cap (count and unattenuated energy).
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
HS=[1.5,4.0,7.5,10.5,13.5,18.0,25.5,36.0,50.0]; CUT=200.0; CAPS=(10.0,15.0,20.0,25.0)
import os; sys.path.insert(0,os.path.expanduser('~/plateau/code')); import cityinfo; EPSG=cityinfo.info(city)[2]
B=pd.read_parquet(BF); tr=pyproj.Transformer.from_crs(6668,EPSG,always_xy=True)
g=shapely.from_wkb(B.wkb.values); g=shapely.transform(g,lambda c: np.c_[tr.transform(c[:,0],c[:,1])]); g=shapely.make_valid(g)
hb=B.height.where(B.height>0).fillna(B.storeys.where(B.storeys<200)*3.0).fillna(7.0).clip(lower=2.5).values
ok=shapely.area(g)>=10; g=g[ok]; hb=hb[ok]; gid=B.gid.values[ok]; isrec=B.rec.values[ok].astype(bool)
cen=shapely.centroid(g); cx,cy=shapely.get_x(cen),shapely.get_y(cen); lon_,lat_=tr.transform(cx,cy,direction='INVERSE')
core=isrec&(lon_>=CORE[0])&(lon_<CORE[1])&(lat_>=CORE[2])&(lat_<CORE[3]); print('buildings',len(g),'receptor buildings',int(core.sum()),flush=True)
def write_empty():
    OUT=pd.DataFrame({'gid':gid[core]})
    OUT['max0_h1']=np.float32(40.0)
    for c in CAPS: OUT[f'max1c{int(c)}_h1']=np.float32(40.0)
    OUT['nrec']=0; OUT.to_parquet(OUTP+'_fac.parquet'); pd.DataFrame([np.zeros(12)],columns=['pairs','e','blk_n','blk_e']+[f'{x}{int(c)}' for c in CAPS for x in ('cap_n','cap_e')]).to_parquet(OUTP+'_st.parquet')
if core.sum()==0: write_empty(); sys.exit(0)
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
tree=shapely.STRtree(g); shapely.prepare(g); _b=shapely.bounds(g); BCX=(_b[:,0]+_b[:,2])/2; BCY=(_b[:,1]+_b[:,3])/2; BR2=(np.hypot(_b[:,2]-_b[:,0],_b[:,3]-_b[:,1])/2+1e-3)**2; st=cKDTree(np.c_[sx,sy]); NH=len(HS); E0=np.zeros((NH,len(rx))); E1=np.zeros((len(CAPS),len(rx))); ST=np.zeros(4+2*len(CAPS)); E1t=np.zeros(len(rx))
capr=np.maximum(hb[rb]-1.5,4.0); t0=time.time(); nray=0
def dif(delta):
    out=np.zeros(len(delta)); m=delta>=1; out[m]=20+10*np.log10(delta[m]); m2=(delta>=0)&(delta<1); out[m2]=5+17.0*np.arcsinh(delta[m2]**0.414)
    m3=(delta<0)&(delta>-0.073); out[m3]=np.minimum(5,np.maximum(0,5-17.0*np.arcsinh(np.abs(delta[m3])**0.414))); return out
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
    j=1; H=HS[1]
    HR=np.minimum(H,capr[ri]); e=sw[si]/(d*d+(HR-sh[si])**2); np.add.at(E0[j],ri,e); att=np.zeros(len(ri))
    if len(q):
        HQ=HR[q]; delta=np.hypot(a,h-hs)+np.hypot(d[q]-a,h-HQ)-np.hypot(d[q],HQ-hs); delta=np.where(h>hs+(HQ-hs)*a/d[q],delta,-1.0)
        np.maximum.at(att,q,dif(delta))
    blk=att>0; ST[0]+=len(ri); ST[1]+=e.sum(); ST[2]+=blk.sum(); ST[3]+=e[blk].sum()
    for k,cp in enumerate(CAPS):
        e1=e*10**(-np.minimum(att,cp)/10); np.add.at(E1[k],ri,e1); at=att>=cp-1e-9; ST[4+2*k]+=at.sum(); ST[5+2*k]+=e[at].sum()
    if (i0//CH)%25==0: print(i0,len(rx),'rays',nray,round(time.time()-t0),'s',flush=True)
L=lambda E: np.clip(10*np.log10(np.maximum(E,1e-30)),40,None)
R=pd.DataFrame({'b':rb}); R['max0_h1']=L(E0[1])
for k,cp in enumerate(CAPS): R[f'max1c{int(cp)}_h1']=L(E1[k])
O=R.groupby('b').max().astype('float32'); O['nrec']=R.groupby('b').size()
O.insert(0,'gid',gid[O.index.values]); O.reset_index(drop=True).to_parquet(OUTP+'_fac.parquet')
pd.DataFrame([ST],columns=['pairs','e','blk_n','blk_e']+[f'{x}{int(c)}' for c in CAPS for x in ('cap_n','cap_e')]).to_parquet(OUTP+'_st.parquet')
print('done',round(time.time()-t0),'s rays',nray,flush=True)
