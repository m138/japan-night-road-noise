"""Run shieldF.py (levels at the residential floors) for the apartment buildings of the listed cities, with 4 workers.
Tiling as in tilesD.py; finished tiles are skipped. Apartment buildings: use 412 or 414, or four or more floors, with allocated population.
usage: tilesF.py city1 city2 ...   (results in ~/plateau/workF/<city>)"""
import sys, os, subprocess, numpy as np, pandas as pd
from multiprocessing import Pool
DX,DY,BX,BY=0.03,0.025,0.004,0.0032; P=os.path.expanduser('~/plateau'); W=f'{P}/workF'; HERE=os.path.dirname(os.path.abspath(__file__))
def part(a):
    C,p,n=a
    d=pd.read_parquet(f'{P}/alloc/{C}_bldgA.parquet',columns=['gid','height','storeys','usage','nf','f0','pop','wkb','rec','lon','lat'])
    u=d.usage.astype(str).str.strip().str.replace('.0','',regex=False); apt=u.isin(['412','414'])|(d.nf.fillna(1)>=4)
    d['rec']=((d.rec==1)&apt&(d['pop']>0)).astype(int); d['top']=1.5+3.0*(d.f0.fillna(1)+d.nf.fillna(1).clip(lower=1)-2)
    ix=np.floor(d.lon/DX).astype(int); iy=np.floor(d.lat/DY).astype(int); cnt=pd.Series(list(zip(ix,iy)))[d.rec.values==1].value_counts(); os.makedirs(f'{W}/{C}/tmp',exist_ok=True); bad=0
    for (i,j) in list(cnt.index)[p::n]:
        out=f'{W}/{C}/t_{i}_{j}_rec.parquet'
        if os.path.exists(out): continue
        x0,x1,y0,y1=i*DX,(i+1)*DX,j*DY,(j+1)*DY; inp=f'{W}/{C}/tmp/in_{i}_{j}.parquet'; o=f'{W}/{C}/tmp/o_{i}_{j}'
        d.loc[(d.lon>=x0-BX)&(d.lon<x1+BX)&(d.lat>=y0-BY)&(d.lat<y1+BY),['gid','height','storeys','wkb','rec','top']].to_parquet(inp)
        with open(f'{W}/{C}/tmp/log_{i}_{j}.txt','w') as f:
            r=subprocess.run([sys.executable,f'{HERE}/shieldF.py',C,inp,f'{P}/src/{C}_sources.parquet',o,str(x0),str(x1),str(y0),str(y1)],stdout=f,stderr=subprocess.STDOUT)
        if r.returncode==0: os.replace(o+'_rec.parquet',out)
        else: bad+=1
        os.remove(inp)
    return C,p,len(cnt),bad
if __name__=='__main__':
    size=lambda C: os.path.getsize(f'{P}/alloc/{C}_bldgA.parquet')
    T=[(C,p,n) for C in sorted(sys.argv[1:],key=size,reverse=True) for n in [16 if size(C)>1e8 else 4 if size(C)>2e7 else 1] for p in range(n)]   # large cities first, in parts
    with Pool(4) as p:
        for k,r in enumerate(p.imap_unordered(part,T,chunksize=1)): print(k+1,len(T),r,flush=True)
    print('ALL DONE',flush=True)
