# Download PLATEAU bldg CityGML per mesh file and parse (gid, height, storeys, usage, footprint). Resumable.
# usage: fetch.py CITY CODE [CODE ...]   (the catalog json of each CODE is downloaded to ~/plateau/catalog/CODE.json from
#   https://api.plateauview.mlit.go.jp/datacatalog/citygml/CODE if it is not there yet)
import sys, json, os, subprocess
from multiprocessing import Pool
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from parse_one import parse
W=os.path.expanduser('~/plateau/bldg')
def one(arg):
    city,code,x,key=arg; out=f"{W}/{city}/pq/{code}_{key}.parquet"
    if os.path.exists(out): return
    tmp=f"{W}/{city}/gml/{code}_{key}.gml"
    for k in range(3):
        r=subprocess.run(['curl','-sfL','--retry','4','-m','3600','-o',tmp,x['url']])
        if r.returncode==0 and os.path.exists(tmp): break
    else: print('FAIL',code,x['code'],flush=True); return
    try: d,nofp=parse(tmp)
    except Exception as e: print('PARSE-ERR',code,x['code'],e,flush=True); os.remove(tmp); return
    d.to_parquet(out+'.tmp'); os.replace(out+'.tmp',out); os.remove(tmp)
    print(city,code,x['code'],len(d),'features',x.get('features'),'nofp',nofp,flush=True)
if __name__=='__main__':
    city=sys.argv[1]; os.makedirs(f'{W}/{city}/pq',exist_ok=True); os.makedirs(f'{W}/{city}/gml',exist_ok=True); jobs=[]
    for code in sys.argv[2:]:
        cat=os.path.expanduser(f'~/plateau/catalog/{code}.json')
        if not os.path.exists(cat):
            os.makedirs(os.path.dirname(cat),exist_ok=True)
            subprocess.run(['curl','-sfL','--retry','4','-o',cat,f'https://api.plateauview.mlit.go.jp/datacatalog/citygml/{code}'],check=True)
        fl=list({x['url']:x for c in json.load(open(cat))['cities'] for x in c['files']['bldg']}.values())   # a file can be listed twice
        n={}
        for x in fl: n[x['code']]=n.get(x['code'],0)+1
        # a mesh code can have several files (e.g. ..._bldg_6697_op.gml and ..._bldg_6697_aac_op.gml): name those by the file name so none is overwritten
        jobs+=[(city,code,x,x['code'] if n[x['code']]==1 else os.path.basename(x['url']).rsplit('.',1)[0]) for x in fl]
    jobs=sorted(jobs,key=lambda j:-(j[2].get('fileSize') or 0))
    print(city,'files',len(jobs),flush=True)
    with Pool(int(os.environ.get('NP','8'))) as p: list(p.imap_unordered(one,jobs))
    print(city,'ALL DONE',flush=True)
