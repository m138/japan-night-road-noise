"""Figure 4: national model vs PLATEAU facade model in the 194 cities.
a: one street block in Osaka (uniform receivers of the national model; most exposed facade without and with shielding)
b: share of residents at or above each threshold (45-70 dB) for the national model, building centroids, facade without / with shielding
c: distance to the nearest census road of residents at >= 60 dB (national receivers; facade model by building centroid and by nearest wall)
d: share >= 60 dB of the 320 municipalities
usage: fig4_comparison.py <res dir> <out .png/.tif/.pdf> [en]"""
import os
import pandas as pd, numpy as np, sys, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy.stats import spearmanr
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','comparison')); import blockmap as bm
RES,OUT=sys.argv[1:3]; EN=len(sys.argv)>3; T=(lambda ja,en: en if EN else ja)
PL=(lambda s: '$\\mathbf{%s}$%s'%(s[0],s[1:]) if EN else s)  # bold panel letter in the English figures
plt.rcParams.update({'font.family':['Liberation Sans'] if EN else ['IPAGothic','DejaVu Sans'],'font.size':7.5,'axes.edgecolor':'#52514e','axes.labelcolor':'#0b0b0b',
                     'xtick.color':'#52514e','ytick.color':'#52514e','axes.spines.top':False,'axes.spines.right':False})
if EN: plt.rcParams.update({'mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.it':'Liberation Sans:italic','mathtext.bf':'Liberation Sans:bold','mathtext.cal':'Liberation Sans','mathtext.sf':'Liberation Sans','mathtext.tt':'Liberation Sans','pdf.fonttype':42})
def save(fig,out):
    # .tif: 600 dpi LZW; .pdf: vector with embedded TrueType fonts; otherwise PNG at 300 dpi
    if out.lower().endswith(('.tif','.tiff')): fig.savefig(out,dpi=600,facecolor='white',pil_kwargs={'compression':'tiff_lzw'})
    elif out.lower().endswith('.pdf'): fig.savefig(out,dpi=600,facecolor='white')
    else: fig.savefig(out,dpi=300,facecolor='white')
NAT,CEN,FACL,FAC,INK2,GRID='#2a78d6','#7a7974','#f6b48f','#eb6834','#52514e','#e5e4e0'
fig=plt.figure(figsize=(7.4,6.0),dpi=300)
gs=fig.add_gridspec(1,3,wspace=0.45,left=0.07,right=0.98,top=0.53,bottom=0.16)
# a: street block
X0,Y0,W=1830*300,12787*300,300
for j,(m,t) in enumerate((('A',T('全国モデル：小地域内の一様な受音点','National model: uniform receivers')),('C',T('外壁面モデル：遮蔽なし','Facade model: no shielding')),('D',T('外壁面モデル：建物の回折','Facade model: building diffraction')))):
    ax=fig.add_axes([0.02+j*0.33,0.66,0.31,0.248]); bm.draw(ax,'osaka',X0,Y0+30,W,240,m); ax.set_title(t,fontsize=7.5,loc='left')
    if j==0: ax.text(-0.02,1.13,PL(T('a　大阪市の街区の例（300 m × 240 m）','a  Example street block in Osaka (300 m × 240 m)')),transform=ax.transAxes,fontsize=9,ha='left',va='bottom')
    if j==2: ax.plot([X0+W-115,X0+W-15],[Y0+30+12,Y0+30+12],color='#0b0b0b',lw=1.5,zorder=5); ax.text(X0+W-65,Y0+30+18,'100 m',ha='center',va='bottom',fontsize=6.5,zorder=5,bbox=dict(facecolor='white',edgecolor='none',pad=0.5))
labs=['<45','45–50','50–55','55–60','60–65','≥65']
h=[Patch(facecolor=c,edgecolor='#8a8984',lw=.3) for c in bm.RAMP]+[Patch(facecolor='#b3b2ad',edgecolor='#8a8984',lw=.3),plt.Line2D([],[],color='#3b3a37',lw=2)]
fig.legend(h,labs+[T('住宅以外','Non-residential'),T('センサス道路','Census road')],loc='upper center',bbox_to_anchor=(0.5,0.655),ncol=8,frameon=False,fontsize=6.5,
           title=T('Lnight（dB）：受音点の値、または建物の最も騒がしい外壁面の値','$L_{\\mathrm{night}}$ (dB): receiver value, or most exposed facade of the building'),title_fontsize=6.5,handlelength=1.4,columnspacing=0.9)
# b: threshold curves
CV=pd.read_csv(f'{RES}/threshold_curves.csv'); CV=CV[(CV.threshold>=45)&(CV.threshold<=70)]
ax=fig.add_subplot(gs[0,0])
for v,c,ls,l in (('A',NAT,'-',T('全国モデル','National model')),('B2',CEN,'--',T('建物の重心（遮蔽なし）','Building centroid (no shielding)')),('C',FACL,'-',T('外壁面（遮蔽なし）','Facade (no shielding)')),('D',FAC,'-',T('外壁面（建物の回折）','Facade (building diffraction)'))):
    ax.plot(CV.threshold,CV[v]*100,color=c,ls=ls,lw=1.6 if v in ('A','D') else 1.2,label=l)
ax.set_yscale('log'); ax.set_ylim(0.03,60); ax.set_xlim(45,70)
ax.axvline(60,color='#8a8984',lw=.6,ls=(0,(4,2)),zorder=0)
for t in (55,65): ax.axvline(t,color='#d3d2cd',lw=.5,ls=(0,(1,2)),zorder=0)
# crossing of A and D (log-linear interpolation between 1 dB steps)
a=CV.set_index('threshold'); dd=np.log(a.A)-np.log(a.D); i=int(np.where((dd.values[:-1]>0)&(dd.values[1:]<=0))[0][0]); t0,t1=dd.index[i],dd.index[i+1]
xc=t0+dd.iloc[i]/(dd.iloc[i]-dd.iloc[i+1]); yc=np.exp(np.interp(xc,[t0,t1],np.log([a.A[t0],a.A[t1]])))*100
ax.plot(xc,yc,'o',ms=4,mfc='#0b0b0b',mec='white',mew=.6,zorder=5)
ax.annotate(T('交点 61.6 dB','Crossover 61.6 dB'),xy=(xc,yc),xytext=(xc+0.8,yc*3.2),fontsize=6.5,ha='left',va='bottom',arrowprops=dict(arrowstyle='-',color='#0b0b0b',lw=.5,shrinkA=1,shrinkB=2))
print('crossing',xc,yc)
ax.set_yticks([0.1,1,10,50],['0.1','1','10','50']); ax.grid(axis='y',color=GRID,lw=.5); ax.set_axisbelow(True)
ax.set_xlabel(T('閾値（dB）','Threshold (dB)')); ax.set_ylabel(T('閾値以上の住民の割合（%）','Residents at or above threshold (%)'))
ax.legend(frameon=True,facecolor='white',edgecolor='none',framealpha=.9,borderpad=0.2,fontsize=6,loc='lower left',handlelength=1.8)
ax.set_title(PL(T('b　閾値ごとの割合','b  Share by threshold')),loc='left',fontsize=9)
# c: distance composition of residents at >= 60 dB
DP=pd.read_csv(f'{RES}/distance_definitions_pooled.csv')
grp={'0-10':'0–20','10-20':'0–20','20-50':'20–50','50-100':'>50','100-200':'>50','200+':'>50'}; order=['0–20','20–50','>50']
leg=dict(zip(order,T(['20 m以内','20〜50 m','50 m超'],['≤20 m','20–50 m','>50 m'])))
rows=[('A','foot',T('全国モデル（受音点）','National model (receiver)')),('D','cent',T('外壁面（建物の重心）','Facade model (building centroid)')),('D','foot',T('外壁面（最も近い外壁）','Facade model (nearest wall)'))]
ax=fig.add_subplot(gs[0,1]); shades=['#3b3a37','#9a9994','#e5e4e0']
for i,(v,d,l) in enumerate(rows):
    x=DP[(DP.variant==v)&(DP['def']==d)].copy(); x['g']=x.band.map(grp); s_=x.groupby('g').w60.sum().reindex(order).fillna(0); s_=s_/s_.sum()*100; left=0
    print(v,d,s_.round(1).to_dict())
    for k,(b,val) in enumerate(s_.items()):
        ax.barh(i,val,left=left,color=shades[k],edgecolor='white',lw=1,height=0.5,label=leg[b] if i==0 else None)
        if val>=5: ax.text(left+val/2,i,f'{val:.0f}',ha='center',va='center',fontsize=6.5,color='white' if k<2 else '#0b0b0b')
        else: ax.text(101.5,i,f'{val:.0f}',ha='left',va='center',fontsize=6.5,color='#0b0b0b',clip_on=False)
        left+=val
ax.set_yticks([]); ax.set_ylim(2.4,-0.75)
for i,(v,d,l) in enumerate(rows): ax.text(0,i-0.3,l,ha='left',va='bottom',fontsize=6.8); ax.set_xlim(0,100); ax.set_xlabel(T('60 dB以上の住民の内訳（%）','Residents at ≥60 dB (%)'))
ax.legend(title=T('道路からの距離','Distance from road'),title_fontsize=6,frameon=False,fontsize=6,ncol=3,loc='upper center',bbox_to_anchor=(0.5,-0.2),handlelength=1,columnspacing=0.8)
ax.set_title(PL(T('c　60 dB以上の住民の距離','c  Distance from road among residents at ≥60 dB')),loc='left',fontsize=9)
ax.spines['left'].set_visible(False); ax.tick_params(axis='y',length=0)
# d: municipalities and wards
U=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str}); U=U[U.main&(U.upop>=1000)]
ax=fig.add_subplot(gs[0,2]); X=U.p60_facade*100; Y=U.p60_national*100; lim=max(X.max(),Y.max())*1.05
ax.plot([0,lim],[0,lim],color='#b8b7b2',lw=.8,zorder=1)
ax.scatter(X,Y,s=8,color=FAC,edgecolor='white',lw=.3,zorder=2,alpha=.9)
ax.set_xlim(0,lim); ax.set_ylim(0,lim); ax.set_aspect('equal'); ax.grid(color=GRID,lw=.5); ax.set_axisbelow(True)
ax.set_xlabel(T('外壁面モデル（%）','Facade model (%)')); ax.set_ylabel(T('全国モデル（%）','National model (%)'))
k=int(round(len(U)*0.2)); qx=np.sort(X.values)[::-1][k-1:k+1].mean(); qy=np.sort(Y.values)[::-1][k-1:k+1].mean()
topx=set(U.muni[X.rank(ascending=False,method='first')<=k]); topy=set(U.muni[Y.rank(ascending=False,method='first')<=k]); ov=len(topx&topy)/k*100
ax.axvline(qx,color='#8a8984',lw=.6,ls=(0,(4,2)),zorder=1); ax.axhline(qy,color='#8a8984',lw=.6,ls=(0,(4,2)),zorder=1)
ax.text(.97,.03,T(f'{len(U)}市区町村\nρ = {spearmanr(X,Y).correlation:.2f}\n上位20%の重なり {ov:.0f}%',f'{len(U)} municipalities\nρ = {spearmanr(X,Y).correlation:.2f}\nTop-20% overlap {ov:.0f}%'),transform=ax.transAxes,ha='right',va='bottom',fontsize=7,linespacing=1.3,bbox=dict(facecolor='white',edgecolor='none',alpha=.85,pad=1))
ax.text(qx,lim*0.995,T(' 上位20%',' top 20%'),fontsize=6,ha='left',va='top',color=INK2)
ax.text(lim*0.995,qy,T('上位20%','top 20%'),fontsize=6,ha='right',va='bottom',color=INK2)
print('top20 overlap',ov,k,qx,qy)
ax.set_title(PL(T('d　市区町村の60 dB以上の割合','d  Municipal shares at ≥60 dB')),loc='left',fontsize=9)
save(fig,OUT); print('ok')
