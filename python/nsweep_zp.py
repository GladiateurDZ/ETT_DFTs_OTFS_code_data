import numpy as np
from pulses import *
from engine import shape_papr, quant_ci
rng=np.random.default_rng(43); M,ZP=64,8; Md=M-ZP; LEV=np.array([-3,-1,1,3])/np.sqrt(10); F=20000; B=500
P={'sinc':from_H(H_sinc()),'RC .22':rc_t(.22),'RC .5':rc_t(.5),'RC 1.0':rc_t(1.0),'farcsech .5':from_H(H_farcsech(.5))}
print(f'Plain ZP-OTFS, M=64 (8 ZP rows), 16-QAM, L=4, {F} frames: PAPR at 1e-3 (dB)')
print('N    '+' '.join(f'{k:>11s}' for k in P)+'   spread')
for N in (1,2,4,8,16,32):
    v={k:[] for k in P}
    for _ in range(F//B):
        X=np.zeros((B,M,N),complex); X[:,:Md]=rng.choice(LEV,(B,Md,N))+1j*rng.choice(LEV,(B,Md,N))
        S=(np.fft.ifft(X,axis=2)*np.sqrt(N)).transpose(0,2,1).reshape(B,-1)
        for k,p in P.items(): v[k].append(shape_papr(S,p))
    row=[quant_ci(np.concatenate(v[k]),1e-3)[0] for k in P]
    print(f'{N:<4d} '+' '.join(f'{x:11.2f}' for x in row)+f'   {max(row)-min(row):.2f}',flush=True)
