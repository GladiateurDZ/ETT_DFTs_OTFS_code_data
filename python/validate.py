import numpy as np, json
from pulses import *
from design import pulse, PF, ACLR
qam=np.array([-3,-1,1,3]); M,N=64,16; Fn=np.fft.fft(np.eye(N))/np.sqrt(N); F=5000
def shape(s,p):
    n=len(s); up=np.zeros(n*L,complex); up[::L]=s; h=np.zeros(n*L); c=len(p)//2; h[:c+1]=p[c:]; h[-c:]=p[:c]
    return np.fft.ifft(np.fft.fft(up)*np.fft.fft(h))
for a in (0.22,0.5):
    D=json.load(open(f'design_a{a}.json'))
    P={'RC':rc_t(a),'mSRC':msrc_t(a),'BTRC':from_H(H_btrc(a)),'farcsech':from_H(H_farcsech(a)),
       'NEW (ACLR<=-50)':pulse(D['-50'],a),'NEW (ACLR<=-60)':pulse(D['-60'],a),'NEW (ACLR<=-65)':pulse(D['-65'],a)}
    rng=np.random.default_rng(77); frames=[]
    for _ in range(F):
        X=(rng.choice(qam,(M,N))+1j*rng.choice(qam,(M,N)))/np.sqrt(10); frames.append(X)
    print(f'alpha={a}: DFT-s-OTFS (Q=1) PAPR at CCDF 1e-3 and 1e-2, {F} frames (same frames for all pulses)')
    for nm,p in P.items():
        v=[]
        for X in frames:
            s=((np.fft.fft(X,axis=1)/np.sqrt(N))@Fn.conj().T).reshape(-1,order='F'); y=shape(s,p); Pw=abs(y)**2; v.append(10*np.log10(Pw.max()/Pw.mean()))
        print(f'  {nm:16s} PF {20*np.log10(PF(p)):5.2f} dB  ACLR {ACLR(p,a):6.1f}  PAPR(1e-2) {np.percentile(v,99):5.2f}  PAPR(1e-3) {np.percentile(v,99.9):5.2f}',flush=True)
