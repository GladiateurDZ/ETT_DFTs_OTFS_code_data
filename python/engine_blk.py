"""Unified PAPR engine = MATLAB Paper4 v2/v3 transmitter: ZP-OTFS M=64 N=16 (8 ZP rows empty), 16-QAM unit power,
Q-group or interleaved-occupancy Doppler DFT spreading, optional FDSS [b/2,1,b/2]/sqrt(1+b^2/2) inside each slot,
L=4 up-sampling, circular pulse filtering (h normalised by sqrt(sum p^2 / L)), PAPR = max/mean over the whole frame."""
import numpy as np
from pulses import L
M,N,ZP=64,16,8; Md=M-ZP; LEV=np.array([-3,-1,1,3])/np.sqrt(10)
def frames(rng,B,idx):
    K=len(idx); X=np.zeros((B,M,N),complex)
    X[:,:Md,:][:,:,idx]=0  # placeholder
    D=rng.choice(LEV,(B,Md,K))+1j*rng.choice(LEV,(B,Md,K))
    return D
def tx(D,idx,mode,Q=None,b=0.0):
    """mode: 'otfs' (no DFT), 'dft' (one K-point DFT over the occupied columns), 'qgroups' (full grid, Q groups)."""
    B=D.shape[0]; K=len(idx); X=np.zeros((B,M,N),complex)
    if mode=='qgroups':
        Kg=N//Q
        for q in range(Q):
            cols=np.arange(q,N,Q); X[:,:Md,cols]=np.fft.fft(D[:,:,cols],axis=2)/np.sqrt(Kg)
    elif mode=='dft': X[:,:Md,idx]=np.fft.fft(D,axis=2)/np.sqrt(K)*np.sqrt(N/K)
    else: X[:,:Md,idx]=D*np.sqrt(N/K)
    z=np.fft.ifft(X,axis=2)*np.sqrt(N)
    if b:
        g=np.array([b/2,1,b/2])/np.sqrt(1+b*b/2); y=np.zeros_like(z)
        y+=g[0]*z; y[:,1:]+=g[1]*z[:,:-1]; y[:,2:]+=g[2]*z[:,:-2]; z=y
    return z.transpose(0,2,1).reshape(B,-1)
def shape_papr(S,p):
    B,n=S.shape; up=np.zeros((B,n*L),complex); up[:,::L]=S
    h=np.zeros(n*L); c=len(p)//2; h[:c+1]=p[c:]; h[-c:]=p[:c]; h=h/np.sqrt((p**2).sum()/L)
    y=np.fft.ifft(np.fft.fft(up,axis=1)*np.fft.fft(h)[None,:],axis=1); P=np.abs(y)**2
    return 10*np.log10(P.max(1)/P.mean(1))
def quant_ci(v,q):
    """empirical quantile at CCDF q with a 95% distribution-free (order-statistic) confidence interval."""
    v=np.sort(v); n=len(v); k=n*(1-q); s=np.sqrt(n*q*(1-q))
    lo,hi,mid=int(np.floor(k-1.96*s)),int(np.ceil(k+1.96*s)),int(round(k))
    return v[min(mid,n-1)],v[max(lo,0)],v[min(hi,n-1)]
def run(cfgs,F,seed=2026,B=500):
    rng=np.random.default_rng(seed); out={c[0]:[] for c in cfgs}
    for _ in range(F//B):
        Dfull=rng.choice(LEV,(B,Md,N))+1j*rng.choice(LEV,(B,Md,N))
        for name,p,mode,Q,step,b in cfgs:
            idx=(np.arange(0,N//(-step)) if step<0 else np.arange(0,N,step)); D=Dfull[:,:,idx]   # step<0: block of N/|step| contiguous bins
            out[name].append(shape_papr(tx(D,idx,mode,Q,b),p))
    return {k:np.concatenate(v) for k,v in out.items()}
