import numpy as np, json, engine_blk as E, pulses as PL
p=PL.rc_t(0.22)
cfgs=[('blk OTFS',p,'otfs',None,-4,0.0),('blk DFT-s',p,'dft',None,-4,0.0),('blk FDSS 0.3',p,'dft',None,-4,0.3),
      ('int OTFS',p,'otfs',None,4,0.0),('int DFT-s',p,'dft',None,4,0.0)]
r=E.run(cfgs,100000,seed=2026); out={k:[float(x) for x in E.quant_ci(v,1e-3)] for k,v in r.items()}
for k,v in out.items(): print(k,'%.2f [%.2f, %.2f]'%tuple(v))
json.dump(out,open('blk_papr.json','w'))
