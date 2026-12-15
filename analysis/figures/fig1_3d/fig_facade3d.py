"""Fig. 1: 3D view of the PLATEAU facade model in one Osaka street block (same block as the 194-city comparison figure, panel a).
a/b: oblique 3D views (three.js renders) without / with building diffraction; facade receiver bands colored by Lnight
c: schematic section of the diffraction path; d: plan of point sources and facade receivers (Lnight at 4 m, with diffraction)
usage: fig_facade3d.py <dir with pa0.png pa.png proj.txt sub.json> <out .png/.tif/.pdf> [en]"""
import json, sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Polygon as MP, Rectangle
from matplotlib.lines import Line2D
from PIL import Image
D,OUT=sys.argv[1:3]; EN=len(sys.argv)>3; T=(lambda ja,en: en if EN else ja)
PL=(lambda s: '$\\mathbf{%s}$%s'%(s[0],s[1:]) if EN else s)  # bold panel letter in the English figures
plt.rcParams.update({'font.family':['Liberation Sans'] if EN else ['IPAGothic','DejaVu Sans'],'font.size':7.5,'axes.edgecolor':'#52514e',
                     'xtick.color':'#52514e','ytick.color':'#52514e'})
if EN: plt.rcParams.update({'mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.it':'Liberation Sans:italic','mathtext.bf':'Liberation Sans:bold','mathtext.cal':'Liberation Sans','mathtext.sf':'Liberation Sans','mathtext.tt':'Liberation Sans','pdf.fonttype':42})
def save(fig,out):
    # .tif: 600 dpi LZW; .pdf: vector with embedded TrueType fonts; otherwise PNG at 300 dpi
    if out.lower().endswith(('.tif','.tiff')): fig.savefig(out,dpi=600,facecolor='white',pil_kwargs={'compression':'tiff_lzw'})
    elif out.lower().endswith('.pdf'): fig.savefig(out,dpi=600,facecolor='white')
    else: fig.savefig(out,dpi=300,facecolor='white')
RAMP=['#e4e2dc','#fde0c5','#f7b27f','#ec7c45','#c94f22','#7d2a10']; EDG=[-1,45,50,55,60,65,200]
col=lambda L: np.array(RAMP)[np.clip(np.searchsorted(EDG,L,side='right')-1,0,5)]
INK,INK2,ROAD,RES,NRES,EDGE='#0b0b0b','#52514e','#3b3a37','#eeede9','#b3b2ad','#8a8984'
# crop the two renders to the union of their non-white boxes
im=[np.asarray(Image.open(f'{D}/{f}').convert('RGB')) for f in ('pa0.png','pa.png')]
nz=np.argwhere(np.any(np.stack([(i<250).any(2) for i in im]),0)); (r0,c0),(r1,c1)=nz.min(0)-12,nz.max(0)+12
im=[i[max(r0,0):r1,max(c0,0):c1] for i in im]
proj=json.loads(open(f'{D}/proj.txt').read().split('PROJ ')[1]); proj=[(x-max(c0,0),y-max(r0,0)) for x,y in proj]
h_img=im[0].shape[0]/im[0].shape[1]
FW=7.4; Wp=3.55; Hp=Wp*h_img; Hleg=0.42; Hbot=1.66; top=0.24; gap=0.30; bot=0.05
FH=top+Hp+Hleg+gap+Hbot+bot
fig=plt.figure(figsize=(FW,FH),dpi=300)
fx=lambda x: x/FW; fy=lambda y: y/FH
for j,(img,t) in enumerate(((im[0],PL(T('a　遮蔽を考えない場合（C）','a  Without shielding (C)'))),(im[1],PL(T('b　建物の回折を入れた場合（D）','b  With building diffraction (D)'))))):
    ax=fig.add_axes([fx(0.08+j*(Wp+0.18)),fy(FH-top-Hp),fx(Wp),fy(Hp)]); ax.imshow(img,interpolation='lanczos'); ax.set_axis_off()
    ax.text(0,1.02,t,transform=ax.transAxes,fontsize=9,ha='left',va='bottom')
    if j==0:
        rx,ry=proj[1]
        ax.annotate(T('センサス道路と点音源','Census road and point sources'),xy=(rx,ry),xytext=(rx-60,ry+330),fontsize=6.5,ha='center',
                    arrowprops=dict(arrowstyle='-',color=INK,lw=.5,shrinkA=1,shrinkB=0))
    else:
        tx,ty=proj[0]
        q=np.array(proj[5:9]+proj[5:6]); ax.plot(q[:,0],q[:,1],color=INK,lw=.7,ls=(0,(4,2)),zorder=5)
        ax.text(q[3,0]+8,q[3,1]-6,'d',fontsize=7.5,ha='left',va='bottom',bbox=dict(facecolor='white',edgecolor='none',alpha=.85,pad=0.5))
        ax.annotate(T('高さ47.3 mの住宅\n最も騒がしい外壁面：\n高さ1.5 mで59 dB、45.8 mで55 dB','47.3 m residential building\nMost exposed facade:\n59 dB at 1.5 m, 55 dB at 45.8 m'),xy=(tx-40,ty+30),xytext=(tx-200,ty-10),fontsize=6.3,ha='right',va='center',linespacing=1.25,
                    bbox=dict(facecolor='white',edgecolor='none',alpha=.85,pad=0.6),arrowprops=dict(arrowstyle='-',color=INK,lw=.5,shrinkA=1,shrinkB=0))
labs=['<45','45–50','50–55','55–60','60–65','≥65']
h=[Patch(facecolor=c,edgecolor=EDGE,lw=.3) for c in RAMP]+[Patch(facecolor=NRES,edgecolor=EDGE,lw=.3),Line2D([],[],color=ROAD,lw=3),
   Line2D([],[],ls='',marker='o',ms=3.5,mfc='white',mec=INK2,mew=.5)]
fig.legend(h,labs+[T('住宅以外','Non-residential'),T('センサス道路','Census road'),T('点音源','Point source')],loc='upper center',bbox_to_anchor=(0.5,fy(FH-top-Hp-0.03)),ncol=9,frameon=False,fontsize=6.5,
           title=T('Lnight（dB）：外壁面の受音点の値（a・b・d）','$L_{\\mathrm{night}}$ (dB) at facade receivers (a, b, d)'),title_fontsize=6.5,handlelength=1.4,columnspacing=0.8)
# c: section schematic (the model treats each crossed building as a thin barrier at its centroid; depth is ignored)
yb=bot; XL=(-12,44); ZL=(-2.6,16.5)
wc=4.2; hc=wc*(ZL[1]-ZL[0])/(XL[1]-XL[0])
ax=fig.add_axes([fx(0.08),fy(yb+Hbot-hc),fx(wc),fy(hc)]); ax.set_xlim(*XL); ax.set_ylim(*ZL); ax.set_aspect('equal'); ax.set_axis_off()
ax.text(XL[0],ZL[1]+0.4,PL(T('c　断面（模式図）：建物の回折','c  Section (schematic): building diffraction')),fontsize=9,ha='left',va='bottom')
ax.plot([XL[0],40],[0,0],color=INK2,lw=.8); ax.add_patch(Rectangle((-7.5,-0.7),15,0.7,fc=ROAD,ec='none'))
ax.text(0,-1.0,T('道路','Road'),ha='center',va='top',fontsize=6.3)
S=(-2.5,0.0); A=(10,19,9.0); B=(25,36,12.0); off=0.3; xs=(A[0]+A[1])/2
ax.add_patch(Rectangle((A[0],0),A[1]-A[0],A[2],fc='#f7f6f3',ec=EDGE,lw=.6,ls=(0,(3,2))))
ax.add_patch(Rectangle((B[0],0),B[1]-B[0],B[2],fc=RES,ec=EDGE,lw=.6))
ax.plot([xs,xs],[0,A[2]],color=INK,lw=1.6,solid_capstyle='butt',zorder=3)
def recs(x0,hh):
    z=sorted(set(min(v,max(hh-1.5,4.0)) for v in [1.5,4,7.5,10.5,13.5,18,25.5,36,50])); return [(x0-off,v) for v in z]
RB=recs(B[0],B[2]); R=(B[0]-off,4.0); E=(xs,A[2])
ax.plot([S[0],R[0]],[S[1],R[1]],color='#9a9994',lw=.8,ls=(0,(3,2)),zorder=2)
ax.plot([S[0],E[0],R[0]],[S[1],E[1],R[1]],color=INK,lw=.8,zorder=3)
ax.text((S[0]+E[0])/2-0.5,(S[1]+E[1])/2+0.5,'a',fontsize=7,style='italic',ha='right',va='bottom')
ax.text((E[0]+R[0])/2+0.6,(E[1]+R[1])/2+0.6,'b',fontsize=7,style='italic',ha='left',va='bottom')
ax.text(6.5,1.9,'c',fontsize=7,style='italic',va='bottom',ha='center',color=INK2)
for x,z in RB: ax.plot(x,z,'o',ms=3,mfc='white',mec=INK,mew=.6,zorder=4)
ax.plot(*R,'o',ms=3.6,mfc=INK,mec=INK,zorder=5); ax.text(R[0]+1.0,R[1],T('受音点（例）','Receiver (example)'),fontsize=6.3,ha='left',va='center')
ax.plot(*S,'o',ms=4,mfc='white',mec=INK,mew=.7,zorder=5)
ax.text(-11.5,1.0,T('点音源','Point source'),fontsize=6.3,ha='left',va='bottom')
ax.annotate(T('横切る建物を重心の位置の\n薄い障壁とみなす（破線の奥行きは考えない）','Intervening building modeled as a thin barrier\nat its centroid (building depth ignored)'),xy=(xs,A[2]+0.2),xytext=(xs-3.0,13.2),fontsize=6.3,ha='left',va='bottom',linespacing=1.25,
            arrowprops=dict(arrowstyle='-',color=INK,lw=.5,shrinkA=1,shrinkB=0))
ax.text(-11.5,15.8,T('行路差 δ = a + b − c','Path length difference δ = a + b − c'),fontsize=6.3,ha='left',va='top')
# d: plan of sources and receivers (rotated so that the road runs left-right)
J=json.load(open(f'{D}/sub.json')); X=(-52,18); Y=(-22,27)
wd=Hbot*(X[1]-X[0])/(Y[1]-Y[0])
ax=fig.add_axes([fx(FW-0.1-wd),fy(yb),fx(wd),fy(Hbot)]); ax.set_xlim(*X); ax.set_ylim(*Y); ax.set_aspect('equal'); ax.set_axis_off()
ax.text(X[0],Y[1]+1.2,PL(T('d　平面：点音源と受音点（高さ4 m）','d  Plan: point sources and receivers (4 m)')),fontsize=9,ha='left',va='bottom')
fr=Rectangle((X[0],Y[0]),X[1]-X[0],Y[1]-Y[0],fc='#f4f3ef',ec='#b8b7b2',lw=.5,zorder=0); ax.add_patch(fr)
for r in J['r']: ax.add_patch(MP(r,fc=ROAD,ec='none',zorder=1))
for b in J['b']: ax.add_patch(MP(b['o'],fc=RES if b['res'] else NRES,ec=EDGE,lw=.4,zorder=2))
for p in ax.patches[1:]: p.set_clip_path(fr)
rc=np.array(J['rec']); m=(rc[:,0]>X[0])&(rc[:,0]<X[1])&(rc[:,1]>Y[0])&(rc[:,1]<Y[1])
ax.scatter(rc[m,0],rc[m,1],s=8,c=col(rc[m,2]),edgecolors=INK2,linewidths=.35,zorder=4)
s=np.array(J['src']); m=(s[:,0]>X[0])&(s[:,0]<X[1]); ax.scatter(s[m,0],s[m,1],s=6,c='white',edgecolors='none',zorder=4)
ss=s[m]; k=np.argmin(np.hypot(ss[:,0]-X[0],ss[:,1]-4.5)+100*(ss[:,1]<0)); sx,sy=ss[k][:2]
ax.annotate(T('点音源','Point\nsource'),xy=(sx,sy),xytext=(X[0]-2.5,sy+1),fontsize=6.3,ha='right',va='center',annotation_clip=False,
            arrowprops=dict(arrowstyle='-',color=INK,lw=.5,shrinkA=1,shrinkB=2.5),zorder=7)
rr=rc[(rc[:,0]>X[0])&(rc[:,0]<X[1])&(rc[:,1]>Y[0])&(rc[:,1]<Y[1])]; k=np.argmin(np.hypot(rr[:,0]-X[0],rr[:,1]+11)+100*(rr[:,1]>-8)); qx,qy=rr[k][:2]
ax.annotate(T('受音点','Receiver'),xy=(qx,qy),xytext=(X[0]-2.5,qy-4),fontsize=6.3,ha='right',va='center',annotation_clip=False,
            arrowprops=dict(arrowstyle='-',color=INK,lw=.5,shrinkA=1,shrinkB=2.5),zorder=7)
ax.plot([X[1]-14,X[1]-4],[-0.6,-0.6],color='white',lw=1.3,zorder=6,solid_capstyle='butt')
ax.text(X[1]-9,0.2,'10 m',ha='center',va='bottom',fontsize=6.3,zorder=6,color='white')
save(fig,OUT); print('saved',OUT,FH,wc,hc,wd)
