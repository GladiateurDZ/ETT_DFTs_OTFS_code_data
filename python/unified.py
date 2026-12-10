import numpy as np, json, time
from engine import *; import pulses as PL
F=100000; t0=time.time(); res={}
a=.22
lib={'sinc/Dirichlet (a=0)':PL.from_H(PL.H_sinc()),'RC':PL.rc_t(a),'mSRC':PL.msrc_t(a),'DJ2':PL.dj2_t(a),'BTRC/fexp':PL.from_H(PL.H_btrc(a)),
     'fsech':PL.from_H(PL.H_fsech(a)),'farcsech':PL.from_H(PL.H_farcsech(a)),'linear roll-off':PL.from_H(PL.H_lroll(a)),'MRC (Lam)':PL.from_H(PL.H_mrc_lam(a)),
     'Gaussian BT=0.3':PL.gauss_t(.3),'rectangular (ZOH)':PL.rect_t()}
cf=[]
for nm,p in lib.items(): cf+= [(nm+'|OTFS',p,'qgroups',16,1,0),(nm+'|DFT-s',p,'qgroups',1,1,0)]
for nm in ('mSRC','DJ2'): cf.append((nm+'|Q4',lib[nm],'qgroups',4,1,0))
cf.append(('RC|Q4',lib['RC'],'qgroups',4,1,0))
rc=lib['RC']
for st,lab in ((1,'full'),(4,'1/4')):
    cf+=[(f'v3 {lab}|OTFS',rc,'otfs',None,st,0),(f'v3 {lab}|DFT-s',rc,'dft',None,st,0),(f'v3 {lab}|DFT-s+FDSS',rc,'dft',None,st,0.3)]
R=run(cf,F)
for k,v in R.items():
    m,l,h=quant_ci(v,1e-3); m2,l2,h2=quant_ci(v,1e-2); res[k]=dict(p3=m,ci3=[l,h],p2=m2,ci2=[l2,h2])
json.dump(res,open('unified_papr.json','w'),indent=1)
print(f'ZP-OTFS M=64 N=16 (8 empty ZP rows), 16-QAM, L=4, alpha=0.22, {F} frames per configuration ({time.time()-t0:.0f}s)')
print('PAPR at CCDF 1e-3 [95% CI] | at 1e-2')
for k,r in res.items(): print(f'  {k:34s} {r["p3"]:6.2f} [{r["ci3"][0]:.2f},{r["ci3"][1]:.2f}] | {r["p2"]:6.2f}')
