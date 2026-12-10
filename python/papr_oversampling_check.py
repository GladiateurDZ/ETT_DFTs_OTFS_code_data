# ETT v7 reviewer point: PAPR convergence with oversampling L = 4, 8, 16 (run 10 Dec 2026, claude-science kernel, 330 s).
# Uses the unchanged engine.py / pulses.py of papr_unified_2026-12-04 and filter_study_2026-12-04; only L is changed.
import sys, numpy as np, json
sys.path.insert(0,'.')
import pulses as PL, engine as EN
F=50000; res={}
for Lx in (4,8,16):
    PL.L=Lx; PL.t=np.arange(-PL.SPAN*Lx,PL.SPAN*Lx+1)/Lx; EN.L=Lx
    lib={'RC':PL.rc_t(.22),'DJ2':PL.dj2_t(.22),'BTRC':PL.from_H(PL.H_btrc(.22))}
    cf=[]
    for nm,p in lib.items(): cf+=[(nm+'|OTFS',p,'qgroups',16,1,0),(nm+'|DFT-s',p,'qgroups',1,1,0)]
    R=EN.run(cf,F,seed=2026,B=250)   # same seed -> same data for every L
    for k,v in R.items():
        m,l,h=EN.quant_ci(v,1e-3); res[f'{k}|L{Lx}']=(round(float(m),3),round(float(l),3),round(float(h),3))
json.dump(res,open('papr_oversampling_check.json','w'),indent=1)
# Output (PAPR at CCDF 1e-3 [95% CI], dB):
# RC    OTFS   L4: 11.92 [11.87,12.00]  L8: 11.96 [11.90,12.05]  L16: 11.97 [11.92,12.05]
# RC    DFT-s  L4: 8.59 [8.56,8.62]  L8: 8.59 [8.56,8.62]  L16: 8.59 [8.56,8.62]
# DJ2   OTFS   L4: 11.98 [11.91,12.07]  L8: 12.03 [11.97,12.12]  L16: 12.04 [11.98,12.12]
# DJ2   DFT-s  L4: 7.83 [7.79,7.90]  L8: 7.83 [7.79,7.90]  L16: 7.83 [7.79,7.90]
# BTRC  OTFS   L4: 11.91 [11.85,12.03]  L8: 11.95 [11.88,12.07]  L16: 11.96 [11.89,12.08]
# BTRC  DFT-s  L4: 8.10 [8.07,8.13]  L8: 8.10 [8.07,8.13]  L16: 8.10 [8.07,8.13]
