# PAPR of the 20-start design with pulse ACLR <= -30 dB (design20_a0.22.json), same engine, seed and frames as unified.py.
import json, numpy as np
import engine as EN, pulses as PL, design
D = json.load(open('design20_a0.22.json'))
p30 = design.pulse(np.array(D['-30']), 0.22); p40 = design.pulse(np.array(D['-40']), 0.22)
cf = [('NEW20-30|DFT-s', p30, 'qgroups', 1, 1, 0), ('NEW20-40|DFT-s', p40, 'qgroups', 1, 1, 0),
      ('NEW20-30|OTFS', p30, 'qgroups', 16, 1, 0)]
R = EN.run(cf, 100000)
out = {k: [float(x) for x in EN.quant_ci(v, 1e-3)] for k, v in R.items()}
json.dump(out, open('pareto20_m30_papr.json', 'w'), indent=1); print(json.dumps(out, indent=1))
