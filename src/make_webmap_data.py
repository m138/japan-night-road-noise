"""Make docs/muni.geojson (simplified municipal polygons with the v4 indicators) for the web map.
Usage: python src/make_webmap_data.py municipalities_v4.gpkg 150 docs/muni.geojson"""
import shapely, geopandas as gpd, json, sys
from shapely.geometry import Polygon, MultiPolygon
g=gpd.read_file(sys.argv[1]).to_crs(3857)
def clean(m):
    ps=[]
    for p in m.geoms:
        if p.area<5e5: continue
        ps.append(Polygon(p.exterior,[h for h in p.interiors if Polygon(h).area>2e6]))
    if not ps: p=max(m.geoms,key=lambda p:p.area); ps=[Polygon(p.exterior)]
    return MultiPolygon(ps)
def polys(x):
    ps=[q for q in shapely.get_parts(x) if q.geom_type=='Polygon' and q.area>0]
    out=[]
    for q in ps: out+= list(q.geoms) if q.geom_type=='MultiPolygon' else [q]
    return MultiPolygon(out)
tol=float(sys.argv[2])
s=[polys(shapely.make_valid(shapely.simplify(clean(m),tol))) for m in g.geometry]
h=g.copy(); h['geometry']=s; h=h.to_crs(4326)
gj=json.loads(h.to_json(drop_id=True))
def rnd(c): return [rnd(x) for x in c] if isinstance(c[0],list) else [round(c[0],4),round(c[1],4)]
for f in gj['features']:
    f['geometry']['coordinates']=rnd(f['geometry']['coordinates']); p=f['properties']
    f['properties']={'c':p['municipality_code'],'n':p['prefecture_ja']+' '+p['municipality_ja'],'pop':int(p['population']),'p45':p['share_ge45_pct'],'p50':p['share_ge50_pct'],'p55':p['share_ge55_pct'],'p60':p['share_ge60_pct'],'p65':p['share_ge65_pct'],'L':p['mean_Lnight_dB']}
t=json.dumps(gj,ensure_ascii=False,separators=(',',':')); open(sys.argv[3],'w').write(t)
print(tol, len(t.encode())/1e6,'MB')
