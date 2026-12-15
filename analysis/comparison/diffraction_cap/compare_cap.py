"""Diffraction cap sensitivity: shares at or above 55/60/65 dB, crossing with the national model, small-area rank correlation
with the national model, and the share of source-receptor paths (4 m facade receptors) whose attenuation reaches the cap.
Sets: the 4 cities of the thick-building check and one dense ward (Higashinari, Osaka). Small areas without buildings keep the national value.
usage: compare_cap.py <out dir> set... (set = city or city:muni)"""
import sys, glob, os, numpy as np, pandas as pd
from scipy.stats import spearmanr
OUT=sys.argv[1]; DD=os.path.expanduser('~/stepwise/decomp'); W=os.path.expanduser('~/stepwise/cap_work'); CAPS=(10,15,20,25)
ED=np.round(np.arange(40,80.01,0.1),1); L=lambda x: np.clip(np.nan_to_num(np.asarray(x,dtype=float),nan=40.0),40,None)
def curve(Lv,w):
    i=np.clip(np.floor((Lv-40)*10+1e-6).astype(int),0,len(ED)-1); h=np.bincount(i,weights=w,minlength=len(ED)); return np.cumsum(h[::-1])[::-1]/w.sum()
def cross(a,d,floor=0.005):
    s=a-d; ok=(np.maximum(a,d)>=floor)&(ED>=45)&(ED<=75)
    for i in range(1,len(ED)):
        if ok[i] and ok[i-1] and s[i-1]>0 and s[i]<=0: return ED[i-1]+0.1*s[i-1]/(s[i-1]-s[i])
    return np.nan
rows=[]; st=[]; pooled={}
for S in sys.argv[2:]:
    c,_,mu=S.partition(':')
    R=pd.read_parquet(f'{DD}/{c}_rec.parquet'); B=pd.read_parquet(f'{DD}/{c}_bld.parquet',columns=['gid','KEY_CODE','pop'])
    if mu: R=R[R.KEY_CODE.str[:5]==mu]; B=B[B.KEY_CODE.str[:5]==mu]
    F=pd.concat([pd.read_parquet(f) for f in glob.glob(f'{W}/{c}/*_fac.parquet')]).drop_duplicates('gid'); B=B.merge(F,on='gid',how='left')
    Rn=R[R.kind=='none']
    V={'A':(L(R.LA),R.w.values,R.KEY_CODE.values),'C':(np.r_[L(B.max0_h1),L(Rn.LA)],np.r_[B['pop'],Rn.w],np.r_[B.KEY_CODE,Rn.KEY_CODE])}
    for cp in CAPS: V[f'D{cp}']=(np.r_[L(B[f'max1c{cp}_h1']),L(Rn.LA)],np.r_[B['pop'],Rn.w],np.r_[B.KEY_CODE,Rn.KEY_CODE])
    sa={}
    for v,(Lv,w,kc) in V.items():
        pooled.setdefault(v,[]).append((Lv,w))
        d=pd.DataFrame({'k':kc,'w':w,'w60':w*(Lv>=60),'w55':w*(Lv>=55),'w65':w*(Lv>=65)}).groupby('k').sum(); sa[v]=d
    cur={v:curve(*V[v][:2]) for v in V}
    for v in V:
        r={'set':S,'variant':v,'pop':V[v][1].sum(),**{f'p{t}':cur[v][np.where(ED==t)[0][0]]*100 for t in (55,60,65)}}
        if v!='A':
            r['cross_A']=cross(cur['A'],cur[v]); r['cross_A_nofloor']=cross(cur['A'],cur[v],0)
            for t in (55,60,65):
                m=(sa['A'].w>=50); x=(sa['A'][f'w{t}']/sa['A'].w)[m]; y=(sa[v][f'w{t}']/sa[v].w).reindex(x.index)
                r[f'rho_sa_p{t}']=spearmanr(x,y,nan_policy='omit').correlation
        rows.append(r)
    s=pd.concat([pd.read_parquet(f) for f in glob.glob(f'{W}/{c}/*_st.parquet')]).sum(); st.append({'set':S,**s.to_dict()})
# pooled over all sets
cur={v:curve(np.concatenate([a for a,_ in pooled[v]]),np.concatenate([b for _,b in pooled[v]])) for v in pooled}
for v in cur:
    r={'set':'all','variant':v,'pop':sum(b.sum() for _,b in pooled[v]),**{f'p{t}':cur[v][np.where(ED==t)[0][0]]*100 for t in (55,60,65)}}
    if v!='A': r['cross_A']=cross(cur['A'],cur[v]); r['cross_A_nofloor']=cross(cur['A'],cur[v],0)
    rows.append(r)
Rr=pd.DataFrame(rows); Rr.to_csv(f'{OUT}/cap_sensitivity.csv',index=False)
St=pd.DataFrame(st); St.loc[len(St)]={'set':'all',**St.drop(columns='set').sum().to_dict()}
for cp in CAPS: St[f'share_n_{cp}']=St[f'cap_n{cp}']/St.pairs*100; St[f'share_e_{cp}']=St[f'cap_e{cp}']/St.e*100
St['blocked_n']=St.blk_n/St.pairs*100; St['blocked_e']=St.blk_e/St.e*100; St.to_csv(f'{OUT}/cap_path_shares.csv',index=False)
pd.set_option('display.width',250); print(Rr.round(3).to_string()); print(St[['set','pairs','blocked_n','blocked_e']+[f'share_{x}_{cp}' for cp in CAPS for x in 'ne']].round(1).to_string())
