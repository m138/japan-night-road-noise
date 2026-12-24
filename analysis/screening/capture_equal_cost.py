"""Capture rates (share of the residents at or above a threshold in the facade model who live in the selected areas) when municipalities or
small areas are added in ranking order until 10-50% of residents (cost pop) or of residential buildings (cost nb). Writes capture_equal_cost.csv.
usage: capture_equal_cost.py"""
from screen_lib import *
print(len(M),len(D),D['pop'].sum(),D.bpop.sum(),(D.nb==0).sum(),M['pop'].sum())
Q=[.1,.2,.3,.4,.5]; rows=[]
for unit,F in (('municipality',M),('small area',D)):
    for t in T:
        K=keys(F,t)
        for a in AL:
            K2={**K,'facade model, share':div(F[f'{a}_{t}'].values,F.bpop.values),'facade model, number per building':div(F[f'{a}_{t}'].values,F.nb.values)}
            for n,k in K2.items():
                o=order(F,k)
                for cost in ('pop','nb'):
                    for q,v in zip(Q,curve(F,o,cost,f'{a}_{t}',Q)): rows.append((unit,t,a,n,cost,q,v))
R=pd.DataFrame(rows,columns=['unit','threshold','alloc','rule','cost','q','captured']); R.to_csv(O+'capture_equal_cost.csv',index=False)
pd.set_option('display.width',250); 
for cost in ('nb','pop'):
    for u in ('small area','municipality'): print(cost,u); print(R[(R.threshold==60)&(R.cost==cost)&(R.unit==u)].pivot_table(index='rule',columns=['alloc','q'],values='captured',sort=False).round(1).to_string())
print(R[(R.threshold!=60)&(R.cost=='nb')&(R.unit=='small area')&(R.q.isin([.2,.3]))].pivot_table(index='rule',columns=['threshold','alloc','q'],values='captured',sort=False).round(0).to_string())
