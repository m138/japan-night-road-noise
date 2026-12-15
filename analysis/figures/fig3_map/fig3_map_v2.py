"""Fig. 3: municipal share of residents at Lnight >= 60 dB (national model), with Okinawa inset
and zoom panels for the Tokyo and Osaka metropolitan areas. Input: municipal_p60.gpkg written by ../municipal_map_data.py.
usage: fig3_map_v2.py <municipal_p60.gpkg> <out.png> [en]"""
import sys, numpy as np, pandas as pd, geopandas as gpd, shapely, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
SRC,OUT=sys.argv[1:3]; EN=len(sys.argv)>3; T=(lambda ja,en: en if EN else ja)
plt.rcParams.update({'font.family':['Liberation Sans'] if EN else ['IPAGothic','DejaVu Sans'],'font.size':8})
G=gpd.read_file(SRC)
bins=[0,1,3,5,10,20,101]; cols=['#cde2fb','#9ec5f4','#6da7ec','#3987e5','#256abf','#104281']
G['cls']=pd.cut(G.p60.fillna(0),bins,right=False,labels=False)
isl=G.muni.str.startswith('47')|G.muni.isin([f'13{c}' for c in ['361','362','363','364','381','382','401','402','421']])
def draw(a,D,edge=None):
    for i,c in enumerate(cols): D[D.cls==i].plot(ax=a,color=c,lw=0 if edge is None else .25,edgecolor=edge or c)
    a.set_aspect('equal')
def frame(a):
    a.set_xticks([]); a.set_yticks([]); a.set_xlabel(''); a.set_ylabel('')
    for sp in a.spines.values(): sp.set_color('#b8b7b2'); sp.set_visible(True); sp.set_linewidth(.6)
box=lambda x0,y0,x1,y1: gpd.GeoSeries([shapely.box(x0,y0,x1,y1)],crs=4326).to_crs(G.crs).total_bounds
def fill_small(g, amin=2e5):
    # drop small interior rings (artifacts of dissolving small areas) so that the zoom panels show municipal boundaries only
    from shapely.geometry import Polygon, MultiPolygon
    parts=g.geoms if g.geom_type=='MultiPolygon' else [g]
    out=[Polygon(p.exterior,[r for r in p.interiors if Polygon(r).area>=amin]) for p in parts if p.geom_type=='Polygon']
    return MultiPolygon(out) if len(out)>1 else out[0]
FW,FH=7.2,5.6
fig=plt.figure(figsize=(FW,FH),dpi=300)
ax=fig.add_axes([0.0,0.0,0.62,0.95]); draw(ax,G[~isl]); ax.set_axis_off()
xmin,ymin,xmax,ymax=G[~isl].total_bounds; ax.set_xlim(xmin,xmax); ax.set_ylim(ymin,ymax)
ax.text(0.0,1.0,T('a　全国','a  Japan'),transform=ax.transAxes,fontsize=9,va='bottom')
ia=ax.inset_axes([0.03,0.70,0.2,0.26]); draw(ia,G[G.muni.str.startswith('47')]); frame(ia)
bb=box(127.6,26.05,128.35,26.9); ia.set_xlim(bb[0],bb[2]); ia.set_ylim(bb[1],bb[3]); ia.set_title(T('沖縄本島','Okinawa Island'),fontsize=7,loc='left')
Z=[('b',T('b　東京圏','b  Tokyo area'),box(139.40,35.42,140.05,35.92),[0.635,0.505,0.36,0.445]),
   ('c',T('c　大阪圏','c  Osaka area'),box(135.25,34.47,135.75,34.86),[0.635,0.02,0.36,0.445])]
for k,ttl,bb,pos in Z:
    ax.add_patch(Rectangle((bb[0],bb[1]),bb[2]-bb[0],bb[3]-bb[1],fill=False,ec='#0b0b0b',lw=.7))
    ax.text(bb[2]+8000,bb[3],k,fontsize=7.5,va='top',ha='left')
    z=fig.add_axes(pos); D=G.cx[bb[0]:bb[2],bb[1]:bb[3]].copy(); D['geometry']=D.geometry.apply(fill_small); draw(z,D,edge='white'); frame(z)
    z.set_xlim(bb[0],bb[2]); z.set_ylim(bb[1],bb[3]); z.set_facecolor('#f4f3ef')
    z.text(0.0,1.01,ttl,transform=z.transAxes,fontsize=9,va='bottom')
    # 10 km scale bar
    x0=bb[0]+0.05*(bb[2]-bb[0]); y0=bb[1]+0.05*(bb[3]-bb[1])
    z.plot([x0,x0+10000],[y0,y0],color='#0b0b0b',lw=1.4,solid_capstyle='butt'); z.text(x0+5000,y0+0.015*(bb[3]-bb[1]),'10 km',ha='center',va='bottom',fontsize=6.5)
labs=T(['1%未満','1〜3%未満','3〜5%未満','5〜10%未満','10〜20%未満','20%以上'],['<1%','1–<3%','3–<5%','5–<10%','10–<20%','≥20%'])
h=[plt.Rectangle((0,0),1,1,color=c) for c in cols]
ax.legend(h,labs,title=T('Lnight 60 dB以上の\n人口割合（市区町村）','Residents at Lnight ≥60 dB\n(municipality)'),loc='lower right',frameon=False,fontsize=7,title_fontsize=7.5)
fig.savefig(OUT,dpi=300,facecolor='white'); print('saved',OUT)
