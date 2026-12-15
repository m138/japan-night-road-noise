# Fig. 2 (roadside validation) and Fig. S1 (mean error remaining by prefecture). usage: fig2_validation.py <RAW dir> <out dir> [en]
# With 'en' the labels are in English and the files are Figure_2.pdf (vector, points rasterized at 600 dpi) and Figure_S1.png.
# RAW holds national_validation_points.csv (the output of cv_rev.py), nat/ (the output of national_rev.py), estat_all/ and geo/ (see analysis/README.md).
import pandas as pd, numpy as np, geopandas as gpd, glob, sys, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
EN=len(sys.argv)>3; T=(lambda ja,en: en if EN else ja)
PL=(lambda s: '$\\mathbf{%s}$%s'%(s[0],s[1:]) if EN else s)  # bold panel letter in the English figures
plt.rcParams.update({'ps.fonttype':3,'pdf.fonttype':42,'font.family':['Liberation Sans'] if EN else ['IPAGothic'],'font.size':9,'axes.edgecolor':'#52514e','axes.labelcolor':'#0b0b0b',
                     'xtick.color':'#52514e','ytick.color':'#52514e','axes.spines.top':False,'axes.spines.right':False,'figure.dpi':150})
RAW,OUT=sys.argv[1],sys.argv[2]
if EN: plt.rcParams.update({'mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.it':'Liberation Sans:italic','mathtext.bf':'Liberation Sans:bold','mathtext.cal':'Liberation Sans','mathtext.sf':'Liberation Sans','mathtext.tt':'Liberation Sans'})
import os; os.makedirs(f'{OUT}/eps',exist_ok=True)
BLUE,ORANGE,INK2='#2a78d6','#eb6834','#52514e'
R=pd.read_csv(f'{RAW}/national_validation_points.csv',dtype={'pref':str}); R['pref']=R.pref.str.zfill(2)
BLK={'北海道・東北':range(1,8),'関東':range(8,15),'中部':range(15,24),'近畿':range(24,31),'中国・四国':range(31,40),'九州・沖縄':range(40,48)}
reg={f'{p:02d}':k for k,v in BLK.items() for p in v}; R['blk']=R.pref.map(reg)
R['rtc']=R.rt.str[0].where(R.rt.str[0].isin(['1','2']),'other')
def corr(tr,te):
    g=tr[tr.grp=='gen'].groupby('blk').err.mean(); m=tr[tr.grp=='mw'].groupby('rtc').err.mean()
    return np.where(te.grp=='gen',te.blk.map(g),te.rtc.map(m))
parts=[]
for p in R.pref.unique():
    te=R[R.pref==p].copy(); te['c']=corr(R[R.pref!=p],te); parts.append(te)
V=pd.concat(parts); V['est_cv']=V.est-V.c; V['err_cv']=V.est_cv-V.meas
# ---- Figure 1: measured vs predicted (x = predicted, y = measured), before / after correction (LOPO) ----
fig,axs=plt.subplots(1,2,figsize=(7.2,3.9),sharex=True,sharey=True)
for ax,col,ttl in [(axs[0],'est',PL(T('(a) 補正前','a  Before calibration'))),(axs[1],'est_cv',PL(T('(b) 補正後（都道府県単位の交差検証）','b  After calibration (leave-one-prefecture-out)')))]:
    for g,c,lab in [('gen',BLUE,'gen'),('mw',ORANGE,'mw')]:
        d=V[V.grp==g]; ax.scatter(d[col],d.meas,s=2,alpha=.25 if g=='gen' else .6,color=c,linewidths=0,label=lab,rasterized=True)
    ax.plot([30,100],[30,100],color=INK2,lw=1,ls='--'); ax.set_xlim(35,95); ax.set_ylim(35,95); ax.set_aspect('equal')
    ax.set_title(ttl,loc='left',fontsize=9); ax.set_xlabel(T('推計Lnight（dB）','Estimated $L_{\\mathrm{night}}$ (dB)')); ax.grid(color='#e5e4e0',lw=.5)
    for g,y0,lab in [('gen',0,T('一般道','Ordinary roads')),('mw',1,T('自動車専用道路','Expressways'))]:
        d=V[V.grp==g]; e=d[col]-d.meas; me=f'{e.mean():+.2f}'.replace('-','−')
        ax.text(.03,.98-.11*y0,T(f'{lab}：平均誤差 {me} dB\nRMSE {np.sqrt((e**2).mean()):.2f} dB、r = {np.corrcoef(d[col],d.meas)[0,1]:.2f}',f'{lab}: mean error {me} dB\nRMSE {np.sqrt((e**2).mean()):.2f} dB, r = {np.corrcoef(d[col],d.meas)[0,1]:.2f}'),transform=ax.transAxes,va='top',fontsize=6.8,color='#0b0b0b',linespacing=1.3)
d=V[V.grp=='gen']; b,a=np.polyfit(d.est_cv,d.meas,1); xx=np.array(np.percentile(d.est_cv,[1,99]))
axs[1].plot(xx,a+b*xx,color='#0b0b0b',lw=1.2)
axs[1].text(xx[1]+0.8,a+b*xx[1],T(f'回帰直線（一般道）\n傾き {b:.2f}',f'Regression line\n(ordinary roads)\nslope {b:.2f}'),fontsize=7,va='center',ha='left',color='#0b0b0b')
axs[0].set_ylabel(T('実測Lnight（dB）','Measured $L_{\\mathrm{night}}$ (dB)'))
h=[plt.Line2D([],[],marker='o',ls='',color=c,ms=4) for c in (BLUE,ORANGE)]; axs[1].legend(h,T(['一般道（11,978件）','自動車専用道路（670件）'],['Ordinary roads (11,978 records)','Expressways (670 records)']),loc='lower right',frameon=False,fontsize=7)
fig.tight_layout()
if EN: fig.savefig(f'{OUT}/Figure_2.pdf',dpi=600)
else: fig.savefig(f'{OUT}/fig1_validation_scatter.png',dpi=300); fig.savefig(f'{OUT}/eps/fig1_validation_scatter.eps')
plt.close()
print('slope',b,'intercept',a)
# ---- Figure 3: residual mean error by prefecture (LOPO, ordinary roads) ----
V['site']=V.pref+'_'+V.jis.astype(str)+'_'+V.point.astype(str)   # monitoring site = prefecture + municipality + point code
def cr_se(d):   # cluster-robust (CR1) standard error of the mean error, clustered by monitoring site (several fiscal years per site)
    u=d.err_cv-d.err_cv.mean(); s=u.groupby(d.site).sum(); G=len(s); return np.sqrt((s**2).sum()*G/(G-1))/len(d)
P=pd.DataFrame([{'pref':p,'n':len(d),'sites':d.site.nunique(),'bias':d.err_cv.mean(),'se':cr_se(d)} for p,d in V[V.grp=='gen'].groupby('pref')])
P.to_csv(f'{OUT}/fig3_data.csv',index=False); PN=pd.read_csv(f'{RAW}/pref_names.csv',dtype={'pref':str}) if False else None
names=dict(zip([f'{i:02d}' for i in range(1,48)],T('北海道 青森 岩手 宮城 秋田 山形 福島 茨城 栃木 群馬 埼玉 千葉 東京 神奈川 新潟 富山 石川 福井 山梨 長野 岐阜 静岡 愛知 三重 滋賀 京都 大阪 兵庫 奈良 和歌山 鳥取 島根 岡山 広島 山口 徳島 香川 愛媛 高知 福岡 佐賀 長崎 熊本 大分 宮崎 鹿児島 沖縄','Hokkaido Aomori Iwate Miyagi Akita Yamagata Fukushima Ibaraki Tochigi Gunma Saitama Chiba Tokyo Kanagawa Niigata Toyama Ishikawa Fukui Yamanashi Nagano Gifu Shizuoka Aichi Mie Shiga Kyoto Osaka Hyogo Nara Wakayama Tottori Shimane Okayama Hiroshima Yamaguchi Tokushima Kagawa Ehime Kochi Fukuoka Saga Nagasaki Kumamoto Oita Miyazaki Kagoshima Okinawa').split()))
P=P.sort_values('bias'); P['nm']=P.pref.map(names)
fig,ax=plt.subplots(figsize=(3.6,7.2)); y=np.arange(len(P))
ax.axvspan(-2,2,color='#f0efec',zorder=0); ax.axvline(0,color=INK2,lw=.8)
ax.errorbar(P.bias,y,xerr=1.96*P.se,fmt='o',ms=4,color=BLUE,ecolor='#86b6ef',elinewidth=1.2,capsize=0)
ax.set_yticks(y); ax.set_yticklabels(P.nm,fontsize=7); ax.set_xlabel(T('補正後に残る平均誤差（dB）\n一般道、都道府県単位の交差検証、\n95%信頼区間（地点クラスター）','Mean error after calibration (dB)\nOrdinary roads, leave-one-prefecture-out,\n95% CI clustered by site'))
ax.set_ylim(-1,len(P)); ax.text(2.05,-0.6,T('±2 dBの範囲','±2 dB'),ha='left',fontsize=7,color=INK2)
fig.tight_layout()
if EN: fig.savefig(f'{OUT}/Figure_S1.png',dpi=300)
else: fig.savefig(f'{OUT}/fig3_residual_bias_by_pref.png',dpi=300); fig.savefig(f'{OUT}/eps/fig3_residual_bias_by_pref.eps')
plt.close()
