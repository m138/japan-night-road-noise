"""Checks of the screening analysis: small areas compared with the top 30% of municipalities at the same residents or buildings,
buildings needed for 80% capture without interpolation, and selection of municipalities by the facade model itself.
usage: checks.py"""
from screen_lib import *
K=keys(D,60); KM=keys(M,60)
o=order(M,KM['national model, share'])[:96]; pq=M['pop'].values[o].sum()/M['pop'].sum(); bq=M.nb.values[o].sum()/M.nb.sum(); print('top30% muni pop',pq,'bld',bq)
for n in ('national model, share','population density','road density','traffic density'):
    print(n,'| small areas at same residents',[round(curve(D,order(D,K[n]),'pop',f'{a}_60',[pq])[0],1) for a in AL],'| at same buildings',[round(curve(D,order(D,K[n]),'nb',f'{a}_60',[bq])[0],1) for a in AL],'| municipalities at 30% residents',[round(curve(M,order(M,KM[n]),'pop',f'{a}_60',[.3])[0],1) for a in AL],'| muni at 37.5% residents',[round(curve(M,order(M,KM[n]),'pop',f'{a}_60',[pq])[0],1) for a in AL])
# buildings needed for 80% capture
for u,F,KK in (('small',D,K),('muni',M,KM)):
    for n in ('national model, share','population density','traffic density','national model, number per building'):
        oo=order(F,KK[n]); r=[]
        for a in AL:
            y=np.r_[0,np.cumsum(F[f'{a}_60'].values[oo])]; c=np.r_[0,np.cumsum(F.nb.values[oo])]; r.append(round(100*c[np.searchsorted(y,.8*y[-1])]/c[-1],1))
        print(u,n,'buildings needed for 80%:',r)
# facade-model-based municipal order: does another order beat it at the same number of municipalities?
for a in AL:
    s=div(M[f'{a}_60'].values,M.bpop.values); v=lambda k:100*M[f'{a}_60'].values[order(M,k)[:96]].sum()/M[f'{a}_60'].sum(); print(a,'by share',round(v(s),1),'by number',round(v(M[f'{a}_60'].values),1),'national share',round(v(KM['national model, share']),1),'pop density',round(v(KM['population density']),1))
