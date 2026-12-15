"""Rotate the block scene so the main census road runs along x, and clip it to a sub-box (diorama) for the 3D figure.
usage: export_sub.py scene.json out.json x0 x1 y0 y1   (box in the rotated frame, metres, y=0 at the road centre line)"""
import os
import json, sys, numpy as np, shapely
from shapely.geometry import Polygon, Point, box as sbox
S=json.load(open(sys.argv[1])); x0,x1,y0,y1=map(float,sys.argv[3:7])
R=[np.array(r) for r in S['r']]; main=max(R,key=len)
P=Polygon(main); mrr=P.minimum_rotated_rectangle; c=np.array(mrr.exterior.coords)[:4]
e=[c[1]-c[0],c[2]-c[1]]; d=max(e,key=lambda v: np.hypot(*v)); th=np.arctan2(d[1],d[0])
if th>np.pi/2: th-=np.pi
if th<-np.pi/2: th+=np.pi
ct,st=np.cos(-th),np.sin(-th)
rot=lambda a: np.c_[a[:,0]*ct-a[:,1]*st, a[:,0]*st+a[:,1]*ct]
cy=rot(np.array(P.centroid.coords))[0,1]
f=lambda a: rot(np.asarray(a,float))-[0,cy]
B=sbox(x0,y0,x1,y1)
blds=[]; polys=[]
for b in S['b']:
    o=f(b['o']); p=Polygon(o,[f(h) for h in b['i']])
    if not B.contains(p.centroid): continue
    blds.append({'h':b['h'],'res':b['res'],'o':np.round(o,2).tolist(),'i':[np.round(f(h),2).tolist() for h in b['i']]}); polys.append(p.buffer(1.0))
U=shapely.union_all(polys)
bands=[]
for q in S['f']:
    a=f([[q[0],q[1]],[q[2],q[3]]]); m=a.mean(0)
    if U.contains(Point(m)): bands.append([*np.round(a.ravel(),2).tolist(),*q[4:]])
CX0,CY0=549150.0,3836250.0
import pandas as pd
SR=pd.read_parquet(os.path.expanduser('~/plateau/src/osaka_sources.parquet')); SR=SR[(abs(SR.x-CX0)<250)&(abs(SR.y-CY0)<250)]
sp=f(np.c_[SR.x-CX0,SR.y-CY0]); m=(sp[:,0]>=x0)&(sp[:,0]<=x1)&(sp[:,1]>=y0)&(sp[:,1]<=y1)
src=np.round(np.c_[sp[m],SR.hs.values[m]],2).tolist()
RC=pd.read_parquet('out_block_rec.parquet'); rp=f(np.c_[RC.x-CX0,RC.y-CY0]); keep=np.array([U.contains(Point(p)) for p in rp])
rec=np.round(np.c_[rp[keep],RC.L1_h1.values[keep],RC.L0_h1.values[keep],RC.cap.values[keep]],2).tolist()
roads=[]
for r in R:
    g=Polygon(f(r)).intersection(B)
    for h in getattr(g,'geoms',[g]):
        if h.geom_type=='Polygon' and not h.is_empty: roads.append(np.round(np.array(h.exterior.coords)[:-1],2).tolist())
json.dump({'W':x1-x0,'H':y1-y0,'cx':(x0+x1)/2,'cy':(y0+y1)/2,'b':blds,'f':bands,'r':roads,'src':src,'rec':rec,'theta_deg':float(np.degrees(th))},open(sys.argv[2],'w'))
print(len(src),'sources',len(rec),'receptors'); print(f'theta {np.degrees(th):.1f} deg, buildings {len(blds)} (res {sum(b["res"] for b in blds)}), bands {len(bands)}, roads {len(roads)}')
