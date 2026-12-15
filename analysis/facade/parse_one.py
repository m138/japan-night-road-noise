# PLATEAU CityGML bldg (1 mesh file) -> gid, height, storeys, usage, footprint wkb (lon/lat)
import sys, numpy as np, pandas as pd, shapely
from lxml import etree
B='{http://www.opengis.net/citygml/building/2.0}'; G='{http://www.opengis.net/gml}'
def parse(path):
    rows=[]; nofp=0
    for ev,el in etree.iterparse(path, tag=B+'Building', huge_tree=True):
        h=el.findtext(B+'measuredHeight'); sa=el.findtext(B+'storeysAboveGround'); us=el.findtext(B+'usage')
        fp=el.find(B+'lod0RoofEdge')
        if fp is None: fp=el.find(B+'lod0FootPrint')
        polys=[]
        if fp is not None:
            for pl in fp.iter(G+'Polygon'):
                ext=pl.find(G+'exterior')
                if ext is None: continue
                a=np.array(ext.findtext('.//'+G+'posList').split(),float).reshape(-1,3)
                if len(a)>=4: polys.append(shapely.Polygon(np.c_[a[:,1],a[:,0]]))
        else: nofp+=1
        if polys:
            g=polys[0] if len(polys)==1 else shapely.union_all(polys)
            rows.append((el.get(G+'id'), float(h) if h else np.nan, float(sa) if sa else np.nan, us, shapely.to_wkb(g)))
        el.clear()
        while el.getprevious() is not None: del el.getparent()[0]
    return pd.DataFrame(rows,columns=['gid','height','storeys','usage','wkb']),nofp
if __name__=='__main__':
    import time; t=time.time(); d,n=parse(sys.argv[1]); print(len(d),n,round(time.time()-t,1),'s'); print(d.usage.value_counts().head(12)); print(d.storeys.describe())
