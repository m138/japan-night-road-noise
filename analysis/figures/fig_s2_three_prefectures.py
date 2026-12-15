"""Supplementary figure: national model (random receptors in each small area) vs residential facade model (10 dB screening) in
Osaka, Hyogo and Wakayama (OpenStreetMap buildings). Japanese labels. Inputs from a2_dwelling_check.py and a2_polygon_size.py."""
import os
import pandas as pd, numpy as np, matplotlib, sys; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'IPAGothic','font.size':8,'axes.edgecolor':'#52514e','axes.labelcolor':'#0b0b0b','xtick.color':'#52514e','ytick.color':'#52514e',
                     'axes.spines.top':False,'axes.spines.right':False})
NAT,FAC,INK2,GRID='#2a78d6','#eb6834','#52514e','#e5e4e0'
B=pd.read_csv(os.path.expanduser('~/out/a2/distance_bands_3pref.csv')); M=pd.read_csv(os.path.expanduser('~/out/a2/municipal_values_3pref.csv'),header=[0,1],index_col=0)
Q=pd.read_csv(os.path.expanduser('~/out/rev2/a2_by_polygon_size_nat_main.csv'),index_col=0)
bands=['0-10','10-20','20-50','50-100','100-200','>200']; blab=['0–10','10–20','20–50','50–100','100–200','200超']
fig,axs=plt.subplots(2,2,figsize=(7.4,6.0),dpi=200)
# a: population by distance band
ax=axs[0,0]; x=np.arange(len(bands)); w=0.38
for i,(s,c,l) in enumerate((('national_random',NAT,'全国モデル（一様配置）'),('facade_screened10',FAC,'外壁面モデル（遮蔽10 dB）'))):
    v=B[B.set==s].set_index('band').reindex(bands).pop_share.values
    ax.bar(x+(i-.5)*w,v,w-0.04,color=c,label=l)
ax.set_xticks(x,blab); ax.set_xlabel('最寄りのセンサス道路からの距離（m）'); ax.set_ylabel('人口の割合（%）'); ax.grid(axis='y',color=GRID,lw=.5); ax.set_axisbelow(True)
ax.set_title('a　受音点の距離の分布',loc='left',fontsize=9); ax.legend(frameon=False,fontsize=7,loc='upper left')
# b: contribution of each band to the share >= 55 and >= 60 dB
ax=axs[0,1]; b5=bands[:5]; x=np.arange(len(b5))
for i,(s,c) in enumerate((('national_random',NAT),('facade_screened10',FAC))):
    d=B[B.set==s].set_index('band').reindex(b5)
    ax.bar(x+(i-.5)*w,d.pop_share*d.p55/100,w-0.04,color=c,alpha=.35)
    ax.bar(x+(i-.5)*w,d.pop_share*d.p60/100,w-0.04,color=c)
ax.set_xticks(x,blab[:5]); ax.set_xlabel('最寄りのセンサス道路からの距離（m）'); ax.set_ylabel('全人口に占める割合（%）'); ax.set_ylim(0,9.2); ax.grid(axis='y',color=GRID,lw=.5); ax.set_axisbelow(True)
tot=lambda s,c: B[(B.set==s)&(B.band=='all')][c].iloc[0]
ax.set_title('b　55 dB以上（薄色）と60 dB以上（濃色）の内訳',loc='left',fontsize=9)
ax.text(.99,.99,f'合計　55 dB以上：全国モデル {tot("national_random","p55"):.1f}%、外壁面 {tot("facade_screened10","p55"):.1f}%\n　　　60 dB以上：全国モデル {tot("national_random","p60"):.1f}%、外壁面 {tot("facade_screened10","p60"):.1f}%\n　　　65 dB以上：全国モデル {tot("national_random","p65"):.1f}%、外壁面 {tot("facade_screened10","p65"):.1f}%',
        transform=ax.transAxes,ha='right',va='top',fontsize=6.5,color='#0b0b0b',bbox=dict(fc='white',ec='none',alpha=.9,pad=1))
# c: municipal p60
ax=axs[1,0]; xm=M['facade_screened10']['p60']; ym=M['national_random']['p60']; pop=M['national_random']['pop']
pref=pd.Series(M.index.astype(str).str.zfill(5).str[:2],index=M.index)
cols={'27':('大阪府','#2a78d6','o'),'28':('兵庫県','#d9822b','s'),'30':('和歌山県','#3c9a5f','^')}
lim=max(xm.max(),ym.max())*1.05; ax.plot([0,lim],[0,lim],color='#b8b7b2',lw=.8,zorder=1)
for pc,(nm,c,mk) in cols.items():
    m=pref==pc; ax.scatter(xm[m],ym[m],s=14,color=c,marker=mk,edgecolor='white',lw=.4,zorder=2,label=f'{nm}（{m.sum()}）')
rho=xm.rank().corr(ym.rank()); ax.set_xlim(0,lim); ax.set_ylim(0,lim); ax.set_aspect('equal'); ax.grid(color=GRID,lw=.5)
ax.set_xlabel('外壁面モデルの60 dB以上の割合（%）'); ax.set_ylabel('全国モデルの60 dB以上の割合（%）')
ax.set_title('c　市区町村の60 dB以上の割合',loc='left',fontsize=9); ax.text(.97,.04,f'151市区町村\nSpearman ρ = {rho:.2f}',transform=ax.transAxes,ha='right',va='bottom',fontsize=7); ax.legend(frameon=False,fontsize=7,loc='upper left')
# d: difference by polygon size quintile
ax=axs[1,1]; x=np.arange(5); lab=['1\n（最小）','2','3','4','5\n（最大）']
for i,(c,l,col) in enumerate((('diff_p55','55 dB以上','#9ec3ee'),('diff_p60','60 dB以上',NAT),('diff_p65','65 dB以上','#1b4f8f'))):
    ax.bar(x+(i-1)*0.26,Q[c].values,0.24,color=col,label=l)
ax.axhline(0,color=INK2,lw=.8); ax.set_xticks(x,lab); ax.set_xlabel('小地域の面積の5分位（中央値 2〜158 ha）'); ax.set_ylabel('全国モデル − 外壁面モデル（ポイント）')
ax.grid(axis='y',color=GRID,lw=.5); ax.set_axisbelow(True); ax.legend(frameon=False,fontsize=7,loc='upper right')
ax.set_title('d　小地域の大きさ別の差（人口加重）',loc='left',fontsize=9)
fig.tight_layout(); fig.savefig(os.path.expanduser('~/out/rev2/fig/fig_facade_3pref_ja.png'),dpi=300); print('ok',rho)
