"""Figure 5 of the paper: sensitivity to the allocation of residents among the facades of a building (194 cities).
a: share of residents at or above each threshold, national model (A) and facade model under three allocations
   (D most exposed receiver; D1 noisier half and D2 all receivers by wall length, apartment buildings only), with the crossovers with A
b: share of the 64 municipalities in the top 20% of each facade estimate (>= 60 dB) that are among the national model's top x% (320 municipalities)
usage: fig_allocation.py <alloc_curves.npz from alloc_curves.py> <unit_alloc.csv from allocation.py> <out .pdf/.png>"""
import pandas as pd, numpy as np, sys, os, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
NPZ,UCSV,OUT=sys.argv[1:4]
plt.rcParams.update({'font.family':['Liberation Sans'],'font.size':7.5,'pdf.fonttype':42,'mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.bf':'Liberation Sans:bold',
                     'axes.edgecolor':'#52514e','axes.labelcolor':'#0b0b0b','xtick.color':'#52514e','ytick.color':'#52514e','axes.spines.top':False,'axes.spines.right':False})
INK,INK2,GRID='#0b0b0b','#52514e','#e5e4e0'
STY={'D':('D: Most exposed receiver','#7a2a0f','-','o'),'D1':('D1: Noisier half','#eb6834',(0,(5,1.5)),'s'),'D2':('D2: By wall length','#e0a100',(0,(1.6,1.2)),'^')}; COL={'D':'D','D1':'D1_apt','D2':'D2_apt'}
# ---- curves
Q=np.load(NPZ); Z=np.load(os.path.expanduser('~/thresholds/unit_curves.npz')); ED=Q['ED']; assert np.allclose(ED,Z['ED']); iA=list(Z['variants']).index('A'); V=list(Q['variants'])
m=np.isin(Z['city'],Q['city']); A=Z['acc'][m,iA].sum(0)/Z['tot'][m,iA].sum()*100
S={k:Q['acc'][:,V.index(c)].sum(0)/Q['tot'].sum()*100 for k,c in COL.items()}
def cross(a,d):
    s=a-d
    for i in range(1,len(ED)):
        if 45<=ED[i-1] and ED[i]<=70+1e-9 and s[i-1]>0 and s[i]<=0:
            t=s[i-1]/(s[i-1]-s[i]); return ED[i-1]+0.1*t, a[i-1]+t*(a[i]-a[i-1])
fig,(ax,bx)=plt.subplots(1,2,figsize=(7.4,3.25)); plt.subplots_adjust(left=0.075,right=0.985,top=0.91,bottom=0.135,wspace=0.24)
r=(ED>=45)&(ED<=70); ax.axvline(60,color='#8a8984',lw=.6,ls=(0,(4,2)),zorder=0)
ax.plot(ED[r],A[r],color='#2a78d6',lw=2,label='A: National model')
for k,(l,c,ls,mk) in STY.items(): ax.plot(ED[r],S[k][r],color=c,ls=ls,lw=1.7,label=l)
for k,(dx,dy) in {'D':(3.2,2.3),'D1':(2.0,2.2),'D2':(-4.4,1.45)}.items():
    x,y=cross(A,S[k]); low=y<0.5; ax.plot(x,y,'o',ms=4.4,mfc='white' if low else INK,mec=INK,mew=1,zorder=6)
    ax.annotate(f'{x:.1f} dB',(x,y),xytext=(x+dx,y*dy),fontsize=7,color=INK,ha='center',va='center',arrowprops=dict(arrowstyle='-',lw=.6,color=INK2,shrinkA=1,shrinkB=3)); print('crossover',k,round(x,2),'share',round(y,2))
ax.set_yscale('log'); ax.set_ylim(0.04,60); ax.set_yticks([0.1,1,10,50],['0.1','1','10','50']); ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
ax.set_xlim(45,70.3); ax.set_xlabel('Threshold (dB)'); ax.set_ylabel('Residents at or above threshold (%)'); ax.grid(color=GRID,lw=.5); ax.set_axisbelow(True)
ax.legend(frameon=False,fontsize=7,loc='lower left',handlelength=2.6); ax.set_title(r'$\mathbf{a}$  Share by threshold',loc='left',fontsize=9)
for t in (55,60,65): print(t,round(A[np.argmin(abs(ED-t))],2),{k:round(v[np.argmin(abs(ED-t))],2) for k,v in S.items()})
# ---- capture
U=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str}); U=U[U.main&(U.upop>=1000)].set_index('muni')
ui={x:i for i,x in enumerate(Z['units'])}; sel=np.array([ui[x] for x in U.index]); pop=U.upop.values; n=len(sel); k20=int(round(.2*n)); order=lambda x: np.lexsort((-pop,-x))
j60=int(np.argmin(abs(ED-60))); oa=order(Z['acc'][sel,iA,j60]/Z['tot'][sel,iA]); X=pd.read_csv(UCSV,dtype={'muni':str,'city':str}); q=np.arange(0,n+1)
bx.plot([0,20,50],[0,100,100],color='#8a8984',lw=.8,ls=(0,(1,1.5)),zorder=1); bx.text(9.3,53,'Upper limit',rotation=62,fontsize=6.5,color=INK2,ha='center',va='center')
bx.plot([0,50],[0,50],color='#8a8984',lw=.8,ls=(0,(4,2)),zorder=1); bx.text(37,33.5,'Random selection',rotation=26,fontsize=6.5,color=INK2,ha='center',va='center')
for k,(l,c,ls,mk) in STY.items():
    x=X[X.variant==COL[k]].set_index('muni'); T=set(order((x.n60/x['pop']).reindex(U.index).values)[:k20]); hit=np.r_[0,np.cumsum([i in T for i in oa])]/k20*100
    h=q<=n/2; bx.plot(q[h]/n*100,hit[h],color=c,ls=ls,lw=1.7,label=l,zorder=3); w=[int(round(p*n)) for p in (.2,.3,.4)]; bx.plot([20,30,40],hit[w],mk,color=c,ms=4.6,mec='white',mew=.6,zorder=5); print(k,[int(round(v*k20/100)) for v in hit[w]],hit[w].round(0))
bx.axvline(30,color='#8a8984',lw=.6,ls=(0,(4,2)),zorder=0); bx.annotate('94–97%',(30,94),xytext=(33.5,79),fontsize=7.5,color=INK,ha='center',arrowprops=dict(arrowstyle='-',lw=.6,color=INK2,shrinkA=0,shrinkB=5))
bx.set_xlim(0,50.5); bx.set_ylim(0,103); bx.set_xlabel('Municipalities selected from the top of the national model (%)'); bx.set_ylabel("Facade model's top 20% captured (%)"); bx.grid(color=GRID,lw=.5); bx.set_axisbelow(True)
bx.set_title(r'$\mathbf{b}$  Capture of highly exposed municipalities (≥60 dB)',loc='left',fontsize=9)
fig.savefig(OUT,dpi=300,facecolor='white'); print('saved',OUT)
