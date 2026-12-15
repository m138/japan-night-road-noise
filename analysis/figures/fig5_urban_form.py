"""Figure 5: variation of the national vs facade comparison with urban context (320 units of the 194 main cities).
a: ratio of the share at or above each threshold, facade model (D) / national model (A), by size class (pooled curves)
b: Spearman rho, partial rho given population density, and top-20% overlap of the unit shares, by threshold
c, d: D/A ratio at 55, 60, 65 dB by quintile of building coverage and of the share of residents within 20 m of a census road
usage: fig5_urban_form.py <res dir> <unit_curves.npz> <out .png/.tif/.pdf> [en]"""
import pandas as pd, numpy as np, sys, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
RES,NZ,OUT=sys.argv[1:4]; EN=len(sys.argv)>4; T=(lambda ja,en: en if EN else ja)
PL=(lambda s: '$\\mathbf{%s}$%s'%(s[0],s[1:]) if EN else s)  # bold panel letter in the English figures
plt.rcParams.update({'font.family':['Liberation Sans'] if EN else ['IPAGothic','DejaVu Sans'],'font.size':7.5,'axes.edgecolor':'#52514e','axes.labelcolor':'#0b0b0b',
                     'xtick.color':'#52514e','ytick.color':'#52514e','axes.spines.top':False,'axes.spines.right':False})
if EN: plt.rcParams.update({'mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.it':'Liberation Sans:italic','mathtext.bf':'Liberation Sans:bold','mathtext.cal':'Liberation Sans','mathtext.sf':'Liberation Sans','mathtext.tt':'Liberation Sans','pdf.fonttype':42})
def save(fig,out):
    # .tif: 600 dpi LZW; .pdf: vector with embedded TrueType fonts; otherwise PNG at 300 dpi
    if out.lower().endswith(('.tif','.tiff')): fig.savefig(out,dpi=600,facecolor='white',pil_kwargs={'compression':'tiff_lzw'})
    elif out.lower().endswith('.pdf'): fig.savefig(out,dpi=600,facecolor='white')
    else: fig.savefig(out,dpi=300,facecolor='white')
GRID='#e5e4e0'; INK='#0b0b0b'
fig,axs=plt.subplots(2,2,figsize=(7.4,6.2),dpi=300); plt.subplots_adjust(left=0.085,right=0.975,top=0.94,bottom=0.09,wspace=0.3,hspace=0.5)
def ratio_axis(ax,lo=0.3,hi=3.2):
    ax.set_yscale('log'); ax.set_ylim(lo,hi); ax.axhline(1,color=INK,lw=.9,zorder=1)
    tk=[t for t in [0.25,0.5,1,2,4,8] if lo<=t<=hi]; ax.set_yticks(tk,[f'{t:g}' for t in tk]); ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator()); ax.grid(axis='y',color=GRID,lw=.5); ax.set_axisbelow(True)
# a
C=pd.read_csv(f'{RES}/curves_by_group_weight.csv'); C=C[C.weight=='pop']; G=pd.read_csv(f'{RES}/crossing_by_group_weight.csv')
ax=axs[0,0]; ratio_axis(ax,0.25,8)
cls=[('ward',T('区（144）','Wards (144)'),'#7a2a0f'),('city200k',T('20万人以上の市（34）','Cities ≥200,000 (34)'),'#c2491f'),('city50k',T('5万〜20万人（89）','Municipalities 50,000–<200,000 (89)'),'#eb6834'),('small',T('5万人未満（53）','Municipalities <50,000 (53)'),'#f2a27b')]
for g,l,c in cls:
    x=C[C.group==g].reset_index(drop=True); m=((x.A>=0.05)&(x.D>=0.05)).values; main=(np.maximum(x.A,x.D)>=0.5).values; r=(x.D/x.A).values; th=x.threshold.values
    i1=np.where(m&main)[0]; ax.plot(th[i1],r[i1],color=c,lw=1.6,label=l)
    i2=np.where(m&~main)[0]
    if len(i2): i2=np.r_[i2[0]-1,i2] if i2[0]-1 in i1 else i2; ax.plot(th[i2],r[i2],color=c,lw=1.2,ls=(0,(2.5,1.5)),alpha=.55)
    gr=G[(G.group==g)&(G.weight=='pop')].iloc[0]
    if np.isfinite(gr.cross_AD): ax.plot(gr.cross_AD,1,'o',ms=3.8,mfc=c,mec='white',mew=.5,zorder=5)
    elif np.isfinite(gr.cross_AD_nofloor) and gr.cross_AD_nofloor<=70: ax.plot(gr.cross_AD_nofloor,1,'o',ms=3.8,mfc='white',mec=c,mew=1,zorder=5)
x=C[C.group=='all']; mm=(np.maximum(x.A,x.D)>=0.5).values; th=x.threshold.values; r=(x.D/x.A).values; k=np.where(mm)[0].max()
ax.plot(th[:k+1],r[:k+1],color=INK,lw=1,ls=(0,(3,2)),label=T('194都市全体','All 194 cities')); ax.plot(th[k:],r[k:],color=INK,lw=1.0,ls=(0,(2.5,1.5)),alpha=.55)
ax.set_xlim(45,70); ax.set_xlabel(T('閾値（dB）','Threshold (dB)')); ax.set_ylabel(T('外壁面モデル／全国モデル','Facade model / national model'))
ax.text(45.4,1.06,T('外壁面モデルが高い','Facade model higher'),fontsize=6,color='#52514e',va='bottom'); ax.text(45.4,0.94,T('全国モデルが高い','National model higher'),fontsize=6,color='#52514e',va='top')
ax.plot([],[],color='#8a8984',lw=1.2,ls=(0,(2.5,1.5)),alpha=.55,label=T('両モデルとも0.5%未満','Both models <0.5%'))
ax.legend(frameon=False,fontsize=6,loc='upper left',bbox_to_anchor=(0.0,0.93),handlelength=1.6)
ax.set_title(PL(T('a　閾値以上の人口割合の比（規模別）','a  Ratio of shares by size class')),loc='left',fontsize=9)
# b
R=pd.read_csv(f'{RES}/ranking_by_threshold.csv'); ax=axs[0,1]
ax.axvspan(66.5,70.5,color='#f1f0ec',zorder=0,lw=0); ax.text(68.5,0.985,T('割合0の\n市区町村が多い','Many municipalities\nwith zero share'),ha='center',va='top',fontsize=5.8,color='#52514e')
for col,l,c,ls in (('rho_AD',T('順位相関 ρ','Spearman ρ'),INK,'-'),('prho_AD',T('偏順位相関（人口密度を調整）','Partial ρ (population density)'),'#7a7974',(0,(3,2))),('top20_AD',T('上位20%の重なり','Top-20% overlap'),'#eb6834','-')):
    ax.plot(R.threshold,R[col],color=c,ls=ls,lw=1.5,label=l)
ax.axvline(60,color='#8a8984',lw=.6,ls=(0,(4,2)),zorder=0)
ax.set_xlim(45,70); ax.set_ylim(0.5,1.0); ax.grid(axis='y',color=GRID,lw=.5); ax.set_axisbelow(True)
ax.set_xlabel(T('閾値（dB）','Threshold (dB)')); ax.set_ylabel(T('相関係数・重なりの割合','Correlation or overlap'))
ax.legend(frameon=False,fontsize=6,loc='lower center',handlelength=1.8)
ax.set_title(PL(T('b　市区町村の順位の対応（320）','b  Agreement of municipal rankings (320)')),loc='left',fontsize=9)
# c, d
Z=np.load(NZ); units=list(Z['units']); VV=list(Z['variants']); ED=Z['ED']; ACC=Z['acc']; TOT=Z['tot']; iv={v:i for i,v in enumerate(VV)}
M=pd.read_csv(f'{RES}/urban_form_outcomes.csv',dtype={'muni':str}); rows=[]
for k,(ind,lab,fmt) in enumerate((('coverage',T('建物被覆率の五分位（括弧内は中央値）','Quintile of building coverage ratio (median in parentheses)'),lambda v: f'{v*100:.0f}%'),
                                  ('nearroad',T('道路から20 m以内に住む住民の割合の五分位（括弧内は中央値）','Quintile of near-road share (median in parentheses)'),lambda v: f'{v*100:.1f}%'))):
    ax=axs[1,k]; ratio_axis(ax,0.4,3.2); M['q']=pd.qcut(M[ind].rank(method='first'),5,labels=False); med=M.groupby('q')[ind].median()
    for t,c,mk in ((55,'#a8a7a2','o'),(60,'#52514e','s'),(65,INK,'^')):
        j=int(np.argmin(np.abs(ED-t))); y=[]
        for q,g in M.groupby('q'):
            ix=[units.index(m) for m in g.muni]; a=ACC[ix,iv['A'],j].sum()/TOT[ix,iv['A']].sum(); d=ACC[ix,iv['D'],j].sum()/TOT[ix,iv['D']].sum(); y.append(d/a)
            rows.append({'indicator':ind,'quintile':q+1,'median':med[q],'threshold':t,'A':a*100,'D':d*100,'D_over_A':d/a})
        ax.plot(range(1,6),y,color=c,marker=mk,ms=3.5,lw=1.4,label=T(f'{t} dB以上',f'≥{t} dB'))
    ax.set_xticks(range(1,6),[f'Q{i+1}\n({fmt(v)})' for i,v in enumerate(med)]); ax.set_xlim(0.7,5.3); ax.set_xlabel(lab); ax.set_ylabel(T('外壁面モデル／全国モデル','Facade model / national model'))
    ax.legend(frameon=False,fontsize=6,loc='upper left',handlelength=1.6)
    ax.set_title(PL(T(['c　建物被覆率','d　道路から20 m以内に住む住民の割合'][k],['c  Building coverage ratio','d  Near-road share (residents within 20 m of a road)'][k])),loc='left',fontsize=9)
pd.DataFrame(rows).to_csv(f'{RES}/fig5_quintiles.csv',index=False)
save(fig,OUT); print('saved',OUT)
