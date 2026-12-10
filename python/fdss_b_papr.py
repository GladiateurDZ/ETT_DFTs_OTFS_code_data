import numpy as np, json, engine as E, pulses as PL
p=PL.rc_t(0.22); cfgs=[]
for st in (1,4):
    for b in (0.15,0.3,0.45): cfgs.append((f'step{st} b={b}',p,'dft',None,st,b))
r=E.run(cfgs,100000,seed=2026)
out={k:E.quant_ci(v,1e-3) for k,v in r.items()}
for k,v in out.items(): print(k, '%.2f [%.2f,%.2f]'%v)
json.dump({k:[float(x) for x in v] for k,v in out.items()},open('fdss_b_papr.json','w'))
