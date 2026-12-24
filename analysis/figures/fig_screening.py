"""Figure 5 of the paper: capture of residents at or above 60 dB in the facade model (D) by screening method and spatial unit.
a: areas added in ranking order until a given share of residents; b: until a given share of residential buildings
   (solid: census small areas; dashed: municipalities). Circles: buildings needed for 80% capture with the national model.
c: capture by city when small areas holding 30% of residents are selected within each city (cities with at least 100 exposed residents).
Reads the inputs of analysis/screening/screen_lib.py (folder $SCREEN).
usage: fig_screening.py <capture_by_city.csv from capture_by_city.py> <out .pdf/.eps/.png>"""
import sys, os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','screening'))
from screen_lib import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
CSV,OUT=sys.argv[1:3]
plt.rcParams.update({'font.family':['Liberation Sans'],'font.size':7.5,'pdf.fonttype':42,'ps.fonttype':42,'mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.bf':'Liberation Sans:bold',
                     'axes.edgecolor':'#52514e','axes.labelcolor':'#0b0b0b','xtick.color':'#52514e','ytick.color':'#52514e','axes.spines.top':False,'axes.spines.right':False})
N=[('national model, share','National model','#7a2a0f',2.0,'#d7bfb7'),('traffic density','Traffic density','#2a78d6',1.4,'#bfd6f2'),('population density','Population density','#6b6a66',1.4,'#d2d2d0')]
fig,ax=plt.subplots(1,3,figsize=(7.6,3.3),sharey=True,gridspec_kw={'width_ratios':[1,1,.72]}); plt.subplots_adjust(left=.066,right=.99,top=.91,bottom=.14,wspace=.09); x=np.linspace(0,.6,301)
for q,cost,xl,tt in ((ax[0],'pop','Residents in selected areas (% of all residents)',r'$\mathbf{a}$  Equal numbers of residents'),(ax[1],'nb','Residential buildings in selected areas (%)',r'$\mathbf{b}$  Equal numbers of buildings')):
    for F,ls,u in ((D,'-','Small areas'),(M,(0,(3.5,1.6)),'Municipalities')):
        K=keys(F,60)
        for n,l,c,lw,_ in N: q.plot(100*x,curve(F,order(F,K[n]),cost,'D_60',x),color=c,ls=ls,lw=lw if ls=='-' else lw*.75,label=f'{u}, {l.lower()}',zorder=4 if ls=='-' else 3)
    q.set_xlim(0,60); q.set_xlabel(xl); q.set_title(tt,loc='left',fontsize=8.8); q.axvline(30,color='#8a8984',lw=.6,ls=(0,(4,2)),zorder=0)
q=ax[1]; q.axhline(80,color='#8a8984',lw=.6,ls=(0,(4,2)),zorder=0)
for F in (D,M):
    o=order(F,keys(F,60)['national model, share']); y=np.r_[0,np.cumsum(F.D_60.values[o])]; c=np.r_[0,np.cumsum(F.nb.values[o])]; v=100*np.interp(.8*y[-1],y,c)/c[-1]; print('buildings for 80%',round(v,1))
    q.plot([v],[80],'o',ms=5,mfc='white',mec='#7a2a0f',mew=1.3,zorder=6); q.annotate(f'{v:.0f}%',(v,80),xytext=(-3,5) if F is D else (3,-11),textcoords='offset points',ha='right' if F is D else 'left',fontsize=7.5)
ax[1].legend(frameon=False,fontsize=6.4,loc='lower right',handlelength=2.6,borderaxespad=.2,labelspacing=.3); ax[0].set_ylabel('Capture of residents at ≥60 dB (%)'); ax[0].set_ylim(0,102)
C=pd.read_csv(CSV); C=C[C.D_exposed>=100]; q=ax[2]
for i,(n,l,c,_,light) in enumerate(N):
    v=C[f'D|{n}|pop'].values; j=np.random.default_rng(3).uniform(-.2,.2,len(v)); q.scatter(i+j,v,s=5,color=light,lw=0,zorder=2); a,m,b=np.percentile(v,[25,50,75])
    q.add_patch(plt.Rectangle((i-.28,a),.56,b-a,fill=False,ec=c,lw=1.1,zorder=4)); q.plot([i-.28,i+.28],[m,m],color=c,lw=2.2,zorder=5); q.text(i+.32,m,f'{m:.0f}',va='center',fontsize=7)
q.set_xticks(range(3),['National\nmodel','Traffic\ndensity','Population\ndensity']); q.set_xlim(-.45,2.6); q.set_title(r'$\mathbf{c}$  By city (30% of residents)',loc='left',fontsize=8.8)
for q in ax: q.grid(color='#e5e4e0',lw=.5); q.set_axisbelow(True)
ax[2].grid(axis='x',visible=False); fig.savefig(OUT,dpi=300); print(len(C),'cities')
