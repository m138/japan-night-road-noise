"""Run shieldA_cap.py (diffraction cap sensitivity) on every tile of the listed cities with 4 workers, mirroring tilesA.py tiling.
usage: tiles_cap.py city1 city2 ..."""
import sys, os, subprocess, numpy as np, pandas as pd
from multiprocessing import Pool
DX,DY,BX,BY=0.03,0.025,0.004,0.0032; W=os.path.expanduser('~/stepwise/cap_work')
def tasks(C):
    C,_,MU=C.partition(':')
    d=pd.read_parquet(os.path.expanduser(f'~/plateau/alloc/{C}_bldgA.parquet'),columns=['gid','height','storeys','wkb','rec','lon','lat','KEY_CODE'])
    if MU: d['rec']=np.where(d.KEY_CODE.str[:5]==MU,d.rec,0)
    ix=np.floor(d.lon/DX).astype(int); iy=np.floor(d.lat/DY).astype(int); key=pd.Series(list(zip(ix,iy)))
    os.makedirs(f'{W}/{C}/tmp',exist_ok=True); out=[]
    for (i,j) in key[d.rec.values==1].value_counts().index:
        if os.path.exists(f'{W}/{C}/t_{i}_{j}_fac.parquet'): continue
        x0,x1,y0,y1=i*DX,(i+1)*DX,j*DY,(j+1)*DY
        s=d[(d.lon>=x0-BX)&(d.lon<x1+BX)&(d.lat>=y0-BY)&(d.lat<y1+BY)]; inp=f'{W}/{C}/tmp/in_{i}_{j}.parquet'; s[['gid','height','storeys','wkb','rec']].to_parquet(inp)
        out.append((C,i,j,inp,x0,x1,y0,y1))
    return out
def run(t):
    C,i,j,inp,x0,x1,y0,y1=t
    r=subprocess.run([sys.executable,os.path.join(os.path.dirname(os.path.abspath(__file__)),'shieldA_cap.py'),C,inp,os.path.expanduser(f'~/plateau/src/{C}_sources.parquet'),f'{W}/{C}/tmp/o_{i}_{j}',str(x0),str(x1),str(y0),str(y1)],
                     stdout=open(f'{W}/{C}/tmp/log_{i}_{j}.txt','w'),stderr=subprocess.STDOUT)
    if r.returncode==0:
        os.replace(f'{W}/{C}/tmp/o_{i}_{j}_st.parquet',f'{W}/{C}/t_{i}_{j}_st.parquet'); os.replace(f'{W}/{C}/tmp/o_{i}_{j}_fac.parquet',f'{W}/{C}/t_{i}_{j}_fac.parquet')
    os.remove(inp); return (C,i,j,r.returncode)
if __name__=='__main__':
    T=[t for C in sys.argv[1:] for t in tasks(C)]; print('tiles',len(T),flush=True)
    with Pool(4) as p:
        for k,r in enumerate(p.imap_unordered(run,T)): print(k+1,len(T),r,flush=True)
    print('ALL DONE',flush=True)
