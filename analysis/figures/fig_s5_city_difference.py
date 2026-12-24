"""Figure S5 of the paper: difference in capture between the national model and traffic density by city
(small areas holding 30% of residents selected within each city; residents at or above 60 dB under D, D1 and D2).
usage: fig_s5_city_difference.py <capture_by_city.csv from capture_by_city.py> <out .pdf/.png>"""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
CSV,OUT=sys.argv[1:3]
plt.rcParams.update({'font.family':['Liberation Sans'],'font.size':7.5,'pdf.fonttype':42,'mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.bf':'Liberation Sans:bold','axes.spines.top':False,'axes.spines.right':False})
C=pd.read_csv(CSV); C=C[C.D_exposed>=100]; fig,ax=plt.subplots(1,3,figsize=(7.2,2.7),sharey=True); plt.subplots_adjust(left=.07,right=.99,top=.88,bottom=.17,wspace=.08); b=np.arange(-40,45,5)
for q,a,t in zip(ax,('D','D1','D2'),(r'$\mathbf{a}$  D',r'$\mathbf{b}$  D1',r'$\mathbf{c}$  D2')):
    d=(C[f'{a}|national model, share|pop']-C[f'{a}|traffic density|pop']).values; n,_,p=q.hist(np.clip(d,-40,40),b,color='#c9c7c0',ec='white',lw=.8)
    for x,r in zip(b,p): r.set_facecolor('#7a2a0f' if x>=0 else '#2a78d6')
    q.plot([np.median(d)]*2,[0,76],color='#0b0b0b',lw=1,ls=(0,(4,2))); q.set_title(t,loc='left',fontsize=9); print(a,(d>0).sum(),(d<0).sum(),round(np.median(d),2))
    q.text(.99,.99,f'National model higher: {(d>0).sum()} cities\nTraffic density higher: {(d<0).sum()} cities\nMedian difference: +{np.median(d):.1f}',transform=q.transAxes,ha='right',va='top',fontsize=6.6,linespacing=1.25)
    q.set_xlabel('Difference in capture rate (points)'); q.set_ylim(0,105)
ax[0].set_ylabel('Number of cities'); fig.savefig(OUT,dpi=300)
