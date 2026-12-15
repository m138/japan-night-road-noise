"""City definitions for the PLATEAU facade check of the paper. Legacy names (7 cities) or a PLATEAU city code (5 digits).
info(city) -> (pref code, census municipality codes, EPSG of the metric CRS, Japanese name)"""
import json, os
LEG={'tokyo23':('13',[f'13{c}' for c in range(101,124)],6691,'東京23区'),'osaka':('27',[f'27{c}' for c in range(102,129)],6690,'大阪市'),
     'sapporo':('01',[f'01{c}' for c in range(101,111)],6680,'札幌市'),'sendai':('04',[f'04{c}' for c in range(101,106)],6678,'仙台市'),
     'nagoya':('23',[f'23{c}' for c in range(101,117)],6675,'名古屋市'),'hiroshima':('34',[f'34{c}' for c in range(101,109)],6671,'広島市'),
     'fukuoka':('40',[f'40{c}' for c in range(131,138)],6670,'福岡市')}
# JGD2011 plane rectangular zone of each prefecture (EPSG = 6668 + zone); Hokkaido -> XII, Okinawa -> XV
ZONE={'42':1,'40':2,'41':2,'43':2,'44':2,'45':2,'46':2,'32':3,'34':3,'35':3,'36':4,'37':4,'38':4,'39':4,'28':5,'31':5,'33':5,
      '18':6,'24':6,'25':6,'26':6,'27':6,'29':6,'30':6,'16':7,'17':7,'21':7,'23':7,'15':8,'19':8,'20':8,'22':8,
      '07':9,'08':9,'09':9,'10':9,'11':9,'12':9,'13':9,'14':9,'02':10,'03':10,'04':10,'05':10,'06':10,'01':12,'47':15}
H=os.path.dirname(os.path.abspath(__file__)); _M=None; _N=None
def munis(code):
    global _M
    if _M is None: _M=json.load(open(f'{H}/munis_pop.json'))
    if code in _M: return [code]
    # designated city: its wards are the census codes after the city code, up to the next designated city code of the prefecture
    # (e.g. Kawasaki 14130 -> 14131-14137, not Sagamihara's 14151-14153)
    c=int(code); nxt=[int(k) for k in _ALL() if k[:2]==code[:2] and k not in _M and int(k)>c]; hi=min(nxt+[c+30])
    return sorted(k for k in _M if k[:2]==code[:2] and c<int(k)<hi)
_A=None
def _ALL():
    global _A
    if _A is None: _A={x['city_code'] for x in json.load(open(f'{H}/plateau_cities.json'))}
    return _A
def name(code):
    global _N
    if _N is None: _N={x['city_code']:x['city'] for x in json.load(open(f'{H}/plateau_cities.json'))}
    return _N.get(code,code)
def info(city):
    if city in LEG: return LEG[city]
    return (city[:2],munis(city),6668+ZONE[city[:2]],name(city))
