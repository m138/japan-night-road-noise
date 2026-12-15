"""Urban form vs the stepwise differences between the national and facade models. 320 units, each unit counts once.
Outcomes at t = 55/60/65 dB (percentage points of residents at or above t):
  d_pop   = P_B2 - P_B   (residents at buildings instead of uniform receptors)
  d_fac   = P_C  - P_B2  (most exposed facade instead of the centroid)
  d_shield= P_C  - P_D   (drop by building screening)
  d_total = P_D  - P_A   (facade model minus national model)
  d_floor = P_F  - P_D   (floor height instead of 4 m)
and relative versions (r_fac = P_C/P_B2, r_shield = P_D/P_C, r_total = P_D/P_A, r_floor = P_F/P_D) where the denominator is >= 0.5%.
1) Spearman rho of each indicator with each outcome; 2) OLS of each outcome on the standardized indicator plus log density and road density
(and the national share P_A at t), with standard errors clustered by city (191 cities).
usage: urban_form_analysis.py <unit_curves.npz> <urban_form_units.csv> <out dir>"""
import pandas as pd, numpy as np, sys, os
from scipy.stats import spearmanr
import statsmodels.formula.api as smf
NZ,UF,OUT=sys.argv[1:4]
Z=np.load(NZ); units=list(Z['units']); VV=list(Z['variants']); ED=Z['ED']; ACC=Z['acc']; TOT=Z['tot']; iv={v:i for i,v in enumerate(VV)}
U=pd.read_csv(os.path.expanduser('~/results/plateauX/unit_values.csv'),dtype={'city':str,'muni':str}); U=U[U.main&(U.upop>=1000)][['muni','cls','upop']]
F=pd.read_csv(UF,dtype={'muni':str,'city':str}); M=U.merge(F,on='muni')
ix=np.array([units.index(m) for m in M.muni])
for t in (55,60,65):
    j=int(np.argmin(np.abs(ED-t))); P={v:ACC[ix,iv[v],j]/TOT[ix,iv[v]]*100 for v in VV}
    for v in VV: M[f'P{v}_{t}']=P[v]
    M[f'd_pop_{t}']=P['B2']-P['B']; M[f'd_fac_{t}']=P['C']-P['B2']; M[f'd_shield_{t}']=P['C']-P['D']; M[f'd_total_{t}']=P['D']-P['A']; M[f'd_floor_{t}']=P['F']-P['D']
    for nm,(a,b) in {'r_fac':('C','B2'),'r_shield':('D','C'),'r_total':('D','A'),'r_floor':('F','D')}.items():
        M[f'{nm}_{t}']=np.where(P[b]>=0.5,P[a]/np.maximum(P[b],1e-9),np.nan)
M['ldens']=np.log(M.dens); M.to_csv(f'{OUT}/urban_form_outcomes.csv',index=False)
IND=['coverage','height','nearroad','roaddens','vkt','dens']; OUTC=['d_pop','d_fac','d_shield','d_total','d_floor','r_fac','r_shield','r_total','r_floor']
rho=[]
for t in (55,60,65):
    for o in OUTC:
        y=M[f'{o}_{t}']
        for i in IND+[f'PA_{t}']:
            k=y.notna(); rho.append({'threshold':t,'outcome':o,'indicator':i.replace(f'_{t}','_t'),'n':int(k.sum()),'rho':spearmanr(M[i][k],y[k]).correlation})
RH=pd.DataFrame(rho); RH.to_csv(f'{OUT}/urban_form_spearman.csv',index=False)
pd.set_option('display.width',250)
print(RH.pivot_table(index=['threshold','outcome'],columns='indicator',values='rho').round(2).to_string())
z=lambda s: (s-s.mean())/s.std()
for c in ['coverage','height','nearroad','roaddens','ldens']: M['z_'+c]=z(M[c])
reg=[]
for t in (55,60,65):
    M['z_PA']=z(M[f'PA_{t}'])
    for o in OUTC:
        for i in ['coverage','height','nearroad','roaddens']:
            for spec,rhs in (('adj',f'z_{i} + z_ldens'+('' if i=='roaddens' else ' + z_roaddens')),('adj_base',f'z_{i} + z_ldens'+('' if i=='roaddens' else ' + z_roaddens')+' + z_PA')):
                d=M[list(dict.fromkeys([f'{o}_{t}','z_'+i,'z_ldens','z_roaddens','z_PA','city']))].dropna().rename(columns={f'{o}_{t}':'y'})
                f=smf.ols('y ~ '+rhs,d).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(d.city)[0]})
                reg.append({'threshold':t,'outcome':o,'indicator':i,'spec':spec,'n':len(d),'coef':f.params['z_'+i],'se':f.bse['z_'+i],'p':f.pvalues['z_'+i],
                            'lo':f.conf_int().loc['z_'+i,0],'hi':f.conf_int().loc['z_'+i,1],'r2':f.rsquared})
RG=pd.DataFrame(reg); RG.to_csv(f'{OUT}/urban_form_regression.csv',index=False)
key=[(55,'d_shield','coverage'),(55,'r_shield','coverage'),(65,'d_fac','nearroad'),(65,'r_fac','nearroad'),(65,'d_floor','height'),(65,'r_floor','height'),(60,'d_total','roaddens'),(55,'d_total','roaddens'),(65,'d_total','roaddens'),(60,'d_total','nearroad'),(60,'r_total','nearroad')]
print(RG.set_index(['threshold','outcome','indicator','spec']).loc[[(a,b,c,s) for a,b,c in key for s in ('adj','adj_base')]].round(3).to_string())
