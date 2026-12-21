"""In which buildings does the share at >= 60 dB fall when residents are divided among the noisier
half of the receivers (D1) instead of being placed at the most exposed receiver (D)?
For each residential building, front = share of the wall length (receiver lengths) whose level is within 3 dB of the building's maximum.
Residents at >= T under D are grouped by front share, building type (apartment = use 412 or 414, or 4 floors or more) and number of receivers;
for each group the table gives its share of the residents at >= T under D and the fraction kept under D1 (D1/D) and D2 (D2/D).
usage: allocation_shape.py <out dir> city1 city2 ..."""
import pandas as pd, numpy as np, glob, os, sys
OUT=sys.argv[1]; CITIES=sys.argv[2:]; os.makedirs(OUT,exist_ok=True); H=os.path.expanduser('~/plateau')
parts=[]
for c in CITIES:
    R=pd.concat([pd.read_parquet(f) for f in glob.glob(f'{H}/workD/{c}/tiles/*_rec.parquet')],ignore_index=True)
    B=pd.read_parquet(f'{H}/alloc/{c}_bldgA.parquet',columns=['gid','usage','nf','pop','rec']); B=B[(B.rec==1)&(B['pop']>0)]
    u=B.usage.astype(str).str.strip().str.replace('.0','',regex=False); B['apt']=u.isin(['412','414'])|(B.nf.fillna(1)>=4)
    R=R.merge(B[['gid','pop','apt','nf']],on='gid',how='inner').sort_values(['gid','L1'],ascending=[True,False]); g=R.groupby('gid',sort=False)
    n=g.L1.transform('size'); k=np.maximum(np.floor(n/2),1); rk=g.cumcount()+1; mx=g.L1.transform('max'); tl=g['len'].transform('sum')
    R['w_half']=np.where(rk<=k,R['pop']/k,0.0); R['w_len']=R['pop']*R['len']/tl; R['near']=np.where(R.L1>=mx-3,R['len'],0.0)/tl
    for T in (60,65):
        R[f'h{T}']=R.w_half*(R.L1>=T); R[f'l{T}']=R.w_len*(R.L1>=T)
    A=g.agg(pop=('pop','first'),apt=('apt','first'),nf=('nf','first'),n=('L1','size'),mx=('L1','max'),front=('near','sum'),h60=('h60','sum'),l60=('l60','sum'),h65=('h65','sum'),l65=('l65','sum'),drop=('L1',lambda x: 0)).reset_index()
    # mean level difference (max - level) over the noisier half, per building
    R['dh']=np.where(rk<=k,(mx-R.L1)/k,0.0); A['dhalf']=g.dh.sum().values
    A['city']=c; parts.append(A.drop(columns=['drop'])); print(c,len(A),flush=True)
A=pd.concat(parts,ignore_index=True); A.to_parquet(f'{OUT}/buildings.parquet')
A['fb']=pd.cut(A.front,[0,0.2,0.35,0.5,1.0001],labels=['<20%','20–35%','35–50%','≥50%'],right=False)
A['nb']=pd.cut(A.n,[0,4,8,16,1e9],labels=['≤4','5–8','9–16','≥17'])
A['fl']=pd.cut(A.nf.fillna(1),[0,2,5,10,1e9],labels=['1–2','3–5','6–10','≥11'])
rows=[]
for T in (60,65):
    E=A[A.mx>=T]; tot=E['pop'].sum()
    def add(name,lab,m):
        e=E[m]; rows.append({'threshold':T,'group':name,'class':lab,'share_of_D':e['pop'].sum()/tot*100,'kept_D1':e[f'h{T}'].sum()/e['pop'].sum()*100,'kept_D2':e[f'l{T}'].sum()/e['pop'].sum()*100,'mean_drop_half_dB':(e['pop']*e.dhalf).sum()/e['pop'].sum(),'median_front':e.front.median()})
    add('all','all',np.ones(len(E),bool))
    add('type','apartment',E.apt.values); add('type','other',~E.apt.values)
    for col,name in (('fb','wall within 3 dB of max'),('nb','receivers'),('fl','floors')):
        for lab in E[col].cat.categories: add(name,lab,(E[col]==lab).values)
T_=pd.DataFrame(rows); T_.to_csv(f'{OUT}/shape_summary.csv',index=False); pd.set_option('display.width',250); print(T_.round(1).to_string())
