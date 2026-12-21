# Split a city's buildings into ~2.7 km tiles (obstacles include buildings ~350 m around), run shieldD.py on tiles with receptor buildings. Resumable.
# usage: tilesD.py city part nparts   (copy shieldD.py and tilesD.py to ~/plateau/code first)
import time, sys, os, subprocess, numpy as np, pandas as pd
C=sys.argv[1]; part,n=int(sys.argv[2]),int(sys.argv[3]); W=os.path.expanduser(f'~/plateau/workD/{C}'); os.makedirs(W+'/tiles',exist_ok=True); os.makedirs(W+'/tmp',exist_ok=True)
d=pd.read_parquet(os.path.expanduser(f'~/plateau/alloc/{C}_bldgA.parquet'),columns=['gid','height','storeys','wkb','rec','lon','lat'])
DX,DY,BX,BY=0.03,0.025,0.004,0.0032
ix=np.floor(d.lon/DX).astype(int); iy=np.floor(d.lat/DY).astype(int); key=pd.Series(list(zip(ix,iy)))
cnt=key[d.rec.values==1].value_counts(); tiles=list(cnt.index)
DEADLINE=float(os.environ.get('DEADLINE','1e18'))   # stop starting new tiles after this time (epoch s); unfinished tiles are picked up on the next run
for k,(i,j) in enumerate(tiles):
    if k%n!=part: continue
    if time.time()>DEADLINE: print('DEADLINE',C,part,flush=True); sys.exit(3)
    out=f'{W}/tiles/t_{i}_{j}_rec.parquet'
    if os.path.exists(out): continue
    x0,x1,y0,y1=i*DX,(i+1)*DX,j*DY,(j+1)*DY
    s=d[(d.lon>=x0-BX)&(d.lon<x1+BX)&(d.lat>=y0-BY)&(d.lat<y1+BY)]; inp=f'{W}/tmp/in_{i}_{j}.parquet'; s[['gid','height','storeys','wkb','rec']].to_parquet(inp)
    r=subprocess.run([sys.executable,os.path.expanduser('~/plateau/code/shieldD.py'),C,inp,os.path.expanduser(f'~/plateau/src/{C}_sources.parquet'),f'{W}/tmp/o_{i}_{j}',str(x0),str(x1),str(y0),str(y1)],
                     stdout=open(f'{W}/tmp/log_{i}_{j}.txt','w'),stderr=subprocess.STDOUT)
    if r.returncode==0: os.replace(f'{W}/tmp/o_{i}_{j}_rec.parquet',out); print('tile',i,j,int(cnt[(i,j)]),'ok',flush=True)
    else: print('tile',i,j,'FAILED',flush=True)
    os.remove(inp)
print('PART DONE',C,part,flush=True)
