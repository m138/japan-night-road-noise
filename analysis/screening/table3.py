"""Cells of Table 3a of the paper: capture rates (D / D1 / D2, >= 60 dB) at 30% of residents and at 30% of residential buildings, and the share of
buildings needed to capture 80%, for municipalities and small areas; last lines: direct selection by the facade model.
usage: table3.py"""
from screen_lib import *
f=lambda v:' / '.join('%.0f'%x for x in v); K={'small areas':(D,keys(D,60)),'municipalities':(M,keys(M,60))}
for n in ('national model, share','traffic density','road density','population density'):
    r=[n]
    for cost in ('pop','nb'):
        for u in ('municipalities','small areas'): F,k=K[u]; r.append(f([curve(F,order(F,k[n]),cost,f'{a}_60',[.3])[0] for a in AL]))
    for u in ('municipalities','small areas'):
        F,k=K[u]; o=order(F,k[n]); c=np.r_[0,np.cumsum(F.nb.values[o])]; r.append(f([100*np.interp(.8*F[f'{a}_60'].sum(),np.r_[0,np.cumsum(F[f'{a}_60'].values[o])],c)/c[-1] for a in AL]))
    print(' | '.join(r))
for cost in ('pop','nb'):
    print('facade direct',cost,[f([curve(F,order(F,div(F[f'{a}_60'].values,F.bpop.values)),cost,f'{a}_60',[.3])[0] for a in AL]) for F in (M,D)])
