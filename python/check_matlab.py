import numpy as np, time
from engine import *; from pulses import rc_t, msrc_t, dj2_t
t0=time.time()
cf=[('RC Q16',rc_t(.22),'qgroups',16,1,0),('RC Q4',rc_t(.22),'qgroups',4,1,0),('RC Q1',rc_t(.22),'qgroups',1,1,0)]
R=run(cf,10000)
print('cross-check vs MATLAB v2 (1e4 frames; MATLAB Table 2: RC 11.89 / 10.75 / 8.56)', f'{time.time()-t0:.0f}s')
for k,v in R.items(): m,l,h=quant_ci(v,1e-3); print(f'  {k:8s} {m:.2f} dB  95% CI [{l:.2f}, {h:.2f}]')
