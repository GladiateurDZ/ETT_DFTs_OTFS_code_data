"""Method 1: PA-aware Nyquist pulse. Same Nyquist family as design.py, but the objective is the in-band
signal-to-distortion ratio (SDR, Bussgang-normalised) at the symbol samples after Rapp PA + Rx LPF, for DFT-s-OTFS."""
import numpy as np, sys
from scipy.optimize import minimize
from pulses import *
from design import pulse, PF, ACLR
qam=np.array([-3,-1,1,3]); M,N=64,16; Fn=np.fft.fft(np.eye(N))/np.sqrt(N)
def rapp(x,ibo,p): A=np.sqrt(10**(ibo/10)*np.mean(abs(x)**2)); return x/(1+(abs(x)/A)**(2*p))**(1/(2*p))
def make_frames(nf,seed,Q=1):
    r=np.random.default_rng(seed); S=[]
    for _ in range(nf):
        X=(r.choice(qam,(M,N))+1j*r.choice(qam,(M,N)))/np.sqrt(10)
        if Q==1: X=np.fft.fft(X,axis=1)/np.sqrt(N)
        S.append((X@Fn.conj().T).reshape(-1,order='F'))
    return np.array(S)
def sdr(p,S,ibo,pa_p,rxbw=0.61):
    n=S.shape[1]; up=np.zeros((S.shape[0],n*L),complex); up[:,::L]=S
    h=np.zeros(n*L); c=len(p)//2; h[:c+1]=p[c:]; h[-c:]=p[:c]; Hf=np.fft.fft(h)
    y=np.fft.ifft(np.fft.fft(up,axis=1)*Hf,axis=1); y=np.stack([rapp(v,ibo,pa_p) for v in y])
    f=np.fft.fftfreq(n*L,1/L); Y=np.fft.fft(y,axis=1); Y[:,np.abs(f)>rxbw]=0; r=np.fft.ifft(Y,axis=1)[:,::L]/h[0]
    g=np.vdot(S.ravel(),r.ravel())/np.vdot(S.ravel(),S.ravel())
    return 10*np.log10(np.mean(abs(g*S)**2)/np.mean(abs(r-g*S)**2))
if __name__=='__main__':
    a=float(sys.argv[1]); ibo=float(sys.argv[2]); pa_p=float(sys.argv[3])
    Str=make_frames(150,1); Ste=make_frames(600,2)
    ref={'RC':rc_t(a),'mSRC':msrc_t(a),'BTRC':from_H(H_btrc(a)),'farcsech':from_H(H_farcsech(a)),'sinc':from_H(H_sinc())}
    print(f'alpha={a}, IBO={ibo} dB, Rapp p={pa_p}: SDR (dB) at symbol samples, DFT-s-OTFS, test set 600 frames')
    for nm,p in ref.items(): print(f'  {nm:10s} SDR {sdr(p,Ste,ibo,pa_p):6.2f}  ACLR(pulse) {ACLR(p,a):6.1f}  PF {20*np.log10(PF(p)):.2f}')
    for tgt in (-45,-55,-65):
        obj=lambda v: -sdr(pulse(v,a),Str,ibo,pa_p)+5*max(0,ACLR(pulse(v,a),a)-tgt)
        best=None
        for s in [np.zeros(4)]+[np.random.default_rng(k).normal(0,.3,4) for k in range(3)]:
            r=minimize(obj,s,method='Nelder-Mead',options={'maxiter':250,'xatol':1e-3,'fatol':1e-3})
            if best is None or r.fun<best.fun: best=r
        p=pulse(best.x,a)
        print(f'  PA-OPT (ACLR<={tgt}) SDR {sdr(p,Ste,ibo,pa_p):6.2f}  ACLR(pulse) {ACLR(p,a):6.1f}  PF {20*np.log10(PF(p)):.2f}  v={np.round(best.x,3).tolist()}',flush=True)
