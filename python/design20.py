"""New Nyquist pulse family for PAPR: H(B + aB x) = (1 - phi(x))/2 on x in [-1,1], phi odd with phi(1)=1
=> Nyquist-I (zero ISI) by construction. phi(x) = b1 sin(pi x/2) + b3 sin(3pi x/2) + b5 sin(5pi x/2) + c x + d x^3.
Objective: minimise the worst-case peak factor PF (corr. 0.97-0.99 with the PAPR of SC-like / DFT-s-OTFS samples)
subject to ACLR(pulse, truncated +-8T) <= target. Pareto sweep over the target."""
import numpy as np, json, sys
from scipy.optimize import minimize
from pulses import *
fgrid=np.arange(-1.5,1.5,2e-4); E=np.exp(2j*np.pi*np.outer(t,fgrid))
def H_param(v,a):
    b3,b5,c,d=v; b1=1+b3-b5-c-d
    def H(f):
        f=np.abs(f); h=np.zeros_like(f); lo=B*(1-a); hi=B*(1+a); h[f<=lo]=1
        m=(f>lo)&(f<hi); x=(f[m]-B)/(a*B)
        phi=b1*np.sin(np.pi*x/2)+b3*np.sin(3*np.pi*x/2)+b5*np.sin(5*np.pi*x/2)+c*x+d*x**3
        h[m]=(1-phi)/2; return h
    return H
def pulse(v,a):
    p=np.real(E@H_param(v,a)(fgrid))*2e-4; return p/p[SPAN*L]
def PF(p):
    ph=p[:-1].reshape(-1,L).T; return np.abs(ph).sum(1).max()/np.sqrt((p**2).sum()/L)
NF=8192
def ACLR(p,a):
    S=np.abs(np.fft.fft(p,NF))**2; f=np.fft.fftfreq(NF,1/L); Bw=(1+a)/2
    return 10*np.log10(0.5*(S[(f>=Bw)&(f<3*Bw)].sum()+S[(f<=-Bw)&(f>-3*Bw)].sum())/S[np.abs(f)<Bw].sum())
def solve(a,target,x0):
    def obj(v):
        p=pulse(v,a); pen=max(0,ACLR(p,a)-target); return 20*np.log10(PF(p))+5*pen+1e-3*np.sum(np.square(v))
    best=None
    for s in x0:
        r=minimize(obj,s,method='Nelder-Mead',options={'maxiter':600,'xatol':1e-4,'fatol':1e-5})
        if best is None or r.fun<best.fun: best=r
    return best.x
if __name__=='__main__':
    a=float(sys.argv[1]); res={}
    rng=np.random.default_rng(0); starts=[np.zeros(4)]+[rng.normal(0,0.3,4) for _ in range(5)]
    rng2=np.random.default_rng(1); starts+=[rng2.normal(0,0.3,4) for _ in range(14)]   # 20 starts: the original 6 + 14 more
    print(f'alpha={a}: reference RC PF={PF(rc_t(a)):.3f} ({20*np.log10(PF(rc_t(a))):.2f} dB) ACLR={ACLR(rc_t(a),a):.1f}')
    for tgt in ([-30,-40,-45,-50,-55,-60,-65] if a<0.3 else [-30,-40,-50,-55,-60,-65,-70]):
        v=solve(a,tgt,starts); p=pulse(v,a)
        isi=np.abs(np.delete(p[::L],SPAN)).max()
        print(f'  target ACLR<={tgt}: PF={PF(p):.3f} ({20*np.log10(PF(p)):.2f} dB), ACLR={ACLR(p,a):.1f}, ISI={isi:.1e}, v={np.round(v,4).tolist()}',flush=True)
        res[str(tgt)]=v.tolist()
    json.dump(res,open(f'design20_a{a}.json','w'))
