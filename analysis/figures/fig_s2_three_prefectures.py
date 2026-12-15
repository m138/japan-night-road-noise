"""Fig. S2: national model (random receivers in each small area) vs simplified facade model (10 dB shielding) in
Osaka, Hyogo and Wakayama (OpenStreetMap buildings). Inputs from a2_dwelling_check.py and a2_polygon_size.py.
usage: fig_s2_three_prefectures.py [out.png] [en]"""
import os
import pandas as pd, numpy as np, matplotlib, sys; matplotlib.use('Agg'); import matplotlib.pyplot as plt
EN=len(sys.argv)>2; T=(lambda ja,en: en if EN else ja)
PL=(lambda s: '$\\mathbf{%s}$%s'%(s[0],s[1:]) if EN else s)  # bold panel letter in the English figures
plt.rcParams.update({'font.family':['Liberation Sans'] if EN else ['IPAGothic'],'font.size':8,'axes.edgecolor':'#52514e','axes.labelcolor':'#0b0b0b','xtick.color':'#52514e','ytick.color':'#52514e',
                     'axes.spines.top':False,'axes.spines.right':False})
if EN: plt.rcParams.update({'mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.it':'Liberation Sans:italic','mathtext.bf':'Liberation Sans:bold','mathtext.cal':'Liberation Sans','mathtext.sf':'Liberation Sans','mathtext.tt':'Liberation Sans'})
NAT,FAC,INK2,GRID='#2a78d6','#eb6834','#52514e','#e5e4e0'
B=pd.read_csv(os.path.expanduser('~/out/a2/distance_bands_3pref.csv')); M=pd.read_csv(os.path.expanduser('~/out/a2/municipal_values_3pref.csv'),header=[0,1],index_col=0)
Q=pd.read_csv(os.path.expanduser('~/out/rev2/a2_by_polygon_size_nat_main.csv'),index_col=0)
bands=['0-10','10-20','20-50','50-100','100-200','>200']; blab=['0–10','10–20','20–50','50–100','100–200',T('200超','>200')]
fig,axs=plt.subplots(2,2,figsize=(7.4,6.0),dpi=200)
# a: population by distance band
ax=axs[0,0]; x=np.arange(len(bands)); w=0.38
for i,(s,c,l) in enumerate((('national_random',NAT,T('全国モデル（一様配置）','National model (uniform receivers)')),('facade_screened10',FAC,T('外壁面モデル（遮蔽10 dB）','Simplified facade model (10 dB shielding)')))):
    v=B[B.set==s].set_index('band').reindex(bands).pop_share.values
    ax.bar(x+(i-.5)*w,v,w-0.04,color=c,label=l)
ax.set_xticks(x,blab); ax.set_xlabel(T('最寄りのセンサス道路からの距離（m）','Distance from nearest census road (m)')); ax.set_ylabel(T('人口の割合（%）','Share of population (%)')); ax.grid(axis='y',color=GRID,lw=.5); ax.set_axisbelow(True)
ax.set_title(PL(T('a　受音点の距離の分布','a  Distance of receivers')),loc='left',fontsize=9); ax.legend(frameon=False,fontsize=7,loc='upper left')
# b: contribution of each band to the share >= 55 and >= 60 dB
ax=axs[0,1]; b5=bands[:5]; x=np.arange(len(b5))
for i,(s,c) in enumerate((('national_random',NAT),('facade_screened10',FAC))):
    d=B[B.set==s].set_index('band').reindex(b5)
    ax.bar(x+(i-.5)*w,d.pop_share*d.p55/100,w-0.04,color=c,alpha=.35)
    ax.bar(x+(i-.5)*w,d.pop_share*d.p60/100,w-0.04,color=c)
ax.set_xticks(x,blab[:5]); ax.set_xlabel(T('最寄りのセンサス道路からの距離（m）','Distance from nearest census road (m)')); ax.set_ylabel(T('全人口に占める割合（%）','Share of total population (%)')); ax.set_ylim(0,9.2); ax.grid(axis='y',color=GRID,lw=.5); ax.set_axisbelow(True)
tot=lambda s,c: B[(B.set==s)&(B.band=='all')][c].iloc[0]
ax.set_title(PL(T('b　55 dB以上（薄色）と60 dB以上（濃色）の内訳','b  Residents at ≥55 dB (light) and ≥60 dB (dark)')),loc='left',fontsize=9)
ax.text(.99,.99,T(f'合計　55 dB以上：全国モデル {tot("national_random","p55"):.1f}%、外壁面 {tot("facade_screened10","p55"):.1f}%\n　　　60 dB以上：全国モデル {tot("national_random","p60"):.1f}%、外壁面 {tot("facade_screened10","p60"):.1f}%\n　　　65 dB以上：全国モデル {tot("national_random","p65"):.1f}%、外壁面 {tot("facade_screened10","p65"):.1f}%',f'Total (national model / facade model)\n≥55 dB: {tot("national_random","p55"):.1f}% / {tot("facade_screened10","p55"):.1f}%\n≥60 dB: {tot("national_random","p60"):.1f}% / {tot("facade_screened10","p60"):.1f}%\n≥65 dB: {tot("national_random","p65"):.1f}% / {tot("facade_screened10","p65"):.1f}%'),
        transform=ax.transAxes,ha='right',va='top',fontsize=6.5,color='#0b0b0b',bbox=dict(fc='white',ec='none',alpha=.9,pad=1))
# c: municipal p60
ax=axs[1,0]; xm=M['facade_screened10']['p60']; ym=M['national_random']['p60']; pop=M['national_random']['pop']
pref=pd.Series(M.index.astype(str).str.zfill(5).str[:2],index=M.index)
cols={'27':(T('大阪府','Osaka'),'#2a78d6','o'),'28':(T('兵庫県','Hyogo'),'#d9822b','s'),'30':(T('和歌山県','Wakayama'),'#3c9a5f','^')}
lim=max(xm.max(),ym.max())*1.05; ax.plot([0,lim],[0,lim],color='#b8b7b2',lw=.8,zorder=1)
for pc,(nm,c,mk) in cols.items():
    m=pref==pc; ax.scatter(xm[m],ym[m],s=14,color=c,marker=mk,edgecolor='white',lw=.4,zorder=2,label=T(f'{nm}（{m.sum()}）',f'{nm} ({m.sum()})'))
rho=xm.rank().corr(ym.rank()); ax.set_xlim(0,lim); ax.set_ylim(0,lim); ax.set_aspect('equal'); ax.grid(color=GRID,lw=.5)
ax.set_xlabel(T('外壁面モデルの60 dB以上の割合（%）','Facade model, share at ≥60 dB (%)')); ax.set_ylabel(T('全国モデルの60 dB以上の割合（%）','National model, share at ≥60 dB (%)'))
ax.set_title(PL(T('c　市区町村の60 dB以上の割合','c  Municipal shares at ≥60 dB')),loc='left',fontsize=9); ax.text(.97,.04,T(f'151市区町村\nSpearman ρ = {rho:.2f}',f'151 municipalities\nSpearman ρ = {rho:.2f}'),transform=ax.transAxes,ha='right',va='bottom',fontsize=7); ax.legend(frameon=False,fontsize=7,loc='upper left')
# d: difference by polygon size quintile
ax=axs[1,1]; x=np.arange(5); lab=T(['1\n（最小）','2','3','4','5\n（最大）'],['1\n(smallest)','2','3','4','5\n(largest)'])
for i,(c,l,col) in enumerate((('diff_p55',T('55 dB以上','≥55 dB'),'#9ec3ee'),('diff_p60',T('60 dB以上','≥60 dB'),NAT),('diff_p65',T('65 dB以上','≥65 dB'),'#1b4f8f'))):
    ax.bar(x+(i-1)*0.26,Q[c].values,0.24,color=col,label=l)
ax.axhline(0,color=INK2,lw=.8); ax.set_xticks(x,lab); ax.set_xlabel(T('小地域の面積の5分位（中央値 2〜158 ha）','Quintile of small-area size (median 2–158 ha)')); ax.set_ylabel(T('全国モデル − 外壁面モデル（ポイント）','National model − facade model (points)'))
ax.grid(axis='y',color=GRID,lw=.5); ax.set_axisbelow(True); ax.legend(frameon=False,fontsize=7,loc='upper right')
ax.set_title(PL(T('d　小地域の大きさ別の差（人口加重）','d  Difference by small-area size (population-weighted)')),loc='left',fontsize=9)
fig.tight_layout(); fig.savefig(sys.argv[1] if len(sys.argv)>1 else os.path.expanduser('~/out/rev2/fig/fig_facade_3pref_ja.png'),dpi=300); print('ok',rho)
