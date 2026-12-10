# Independent PAPR check of the Pareto design with pulse ACLR <= -60 dB (Appendix B), same engine, seed and frames as unified.py.
# Run from this folder. Output: ../results/python/pareto_new60_papr.json (PAPR at CCDF 1e-3 with 95% order-statistic CI).
import json, numpy as np
import engine as EN, pulses as PL, design
D = json.load(open('../results/python/design_a0.22.json'))
new60 = design.pulse(np.array(D['-60']), 0.22)
cf = [('RC|DFT-s', PL.rc_t(.22), 'qgroups', 1, 1, 0), ('NEW-60|DFT-s', new60, 'qgroups', 1, 1, 0),
      ('RC|OTFS', PL.rc_t(.22), 'qgroups', 16, 1, 0), ('NEW-60|OTFS', new60, 'qgroups', 16, 1, 0)]
R = EN.run(cf, 100000)                     # seed 2026, B = 500, as in unified.py
out = {k: [float(x) for x in EN.quant_ci(v, 1e-3)] for k, v in R.items()}
json.dump(out, open('../results/python/pareto_new60_papr.json', 'w'), indent=1); print(json.dumps(out, indent=1))
