import numpy as np, sys, json
exec(open('dfts.py').read().split("F=2000")[0])   # pulses, spread, constants (M,N,L,span,t)
RXBW=1.0; RXBW_MODE='signal'   # rx061 copy: receive LPF |f|<(1+alpha)/(2T)
ZP=8; Md=M-ZP; NM=M*N; df=30e3; fc=4e9; v=500/3.6
kmax=v*fc/3e8/(df/N)
EVA_d=np.array([0,30,150,310,370,710,1090,1730,2510]); EVA_p=np.array([0,-1.5,-1.4,-3.6,-.6,-9.1,-7,-12,-16.9])
Ts=1/(M*df); lt=np.round(EVA_d*1e-9/Ts).astype(int); pw=10**(EVA_p/10); pw/=pw.sum()
Fn=np.fft.fft(np.eye(N))/np.sqrt(N)
lev=np.array([-3,-1,1,3]); gray=np.array([0,1,3,2])  # gray index -> level
def mod(bits):
    b=bits.reshape(-1,4); i=lev[gray[b[:,0]*2+b[:,1]]]; q=lev[gray[b[:,2]*2+b[:,3]]]
    return (i+1j*q)/np.sqrt(10)
inv=np.argsort(gray)
def demod(x):
    x=x*np.sqrt(10)
    def d(r):
        k=np.clip(np.round((r+3)/2),0,3).astype(int); g=inv[k]; return np.stack([g>>1,g&1],1)
    return np.concatenate([d(x.real),d(x.imag)],1).reshape(-1)
def unspread(Y,Q):
    K=N//Q; X=np.zeros_like(Y)
    for q in range(Q):
        idx=np.arange(q,N,Q); X[:,idx]=np.fft.ifft(Y[:,idx],axis=1)*np.sqrt(K)
    return X
def channel():
    h=np.sqrt(pw/2)*(rng.standard_normal(9)+1j*rng.standard_normal(9)); k=kmax*np.cos(2*np.pi*rng.random(9))
    q=np.arange(NM); gs=np.zeros((lt.max()+1,NM),complex)
    for i in range(9): gs[lt[i]]+=h[i]*np.exp(1j*2*np.pi*k[i]*(q-lt[i])/NM)
    return gs
def Gblocks(gs):
    G=np.zeros((N,M,M),complex)
    for n in range(N):
        for l in np.unique(lt):
            m=np.arange(l,M); G[n,m,m-l]+=gs[l,m+n*M]
    return G
def rapp(x,ibo,p=2):
    A=np.sqrt(10**(ibo/10)*np.mean(abs(x)**2)); return x/(1+(abs(x)/A)**(2*p))**(1/(2*p))
def txrx_pa(s,p,alpha,ibo):
    # periodic pulse shaping at L samples/symbol, PA, ideal LPF |f|<(1+alpha)/2T, sample at kT
    n=len(s); up=np.zeros(n*L,complex); up[::L]=s
    h=np.zeros(n*L); c=len(p)//2; h[:c+1]=p[c:]; h[-c:]=p[:c]
    pn=h/np.sqrt((p**2).sum()/L)
    y=np.fft.ifft(np.fft.fft(up)*np.fft.fft(pn))
    papr=10*np.log10((abs(y)**2).max()/(abs(y)**2).mean())
    if ibo is not None: y=rapp(y,ibo)
    Yf=np.fft.fft(y); f=np.fft.fftfreq(n*L,1/L); Yf[abs(f)>(RXBW if RXBW_MODE=='fixed' else (1+alpha)/2)]=0
    Pf=np.fft.fft(pn)                              # undo pulse spectrum (Nyquist => sample directly)
    r=np.fft.ifft(Yf)[::L]*L/ (pn[0]) /L * 1.0
    return r,papr
def frame(cfgs,ibos,snr):
    bits=rng.integers(0,2,Md*N*4); d=mod(bits); X=np.zeros((M,N),complex); X[:Md,:]=d.reshape(Md,N)
    gs=channel(); G=Gblocks(gs); no=10**(-snr/10)
    noise=np.sqrt(no/2)*(rng.standard_normal(NM)+1j*rng.standard_normal(NM))
    errs=np.zeros((len(cfgs),len(ibos)))
    for ci,(Q,p,a) in enumerate(cfgs):
        Xs=spread(X,Q); s=(Xs@Fn.conj().T).reshape(-1,order='F')
        for ii,ibo in enumerate(ibos):
            sr,_=txrx_pa(s,p,a,ibo)
            r=np.zeros(NM,complex)
            for n in range(N): r[n*M:(n+1)*M]=G[n]@sr[n*M:(n+1)*M]
            r+=noise
            S=np.zeros((M,N),complex)
            for n in range(N):
                Gn=G[n]; S[:,n]=np.linalg.solve(Gn.conj().T@Gn+no*np.eye(M),Gn.conj().T@r[n*M:(n+1)*M])
            Xh=unspread(S@Fn,Q)
            errs[ci,ii]=(demod(Xh[:Md,:].reshape(-1))!=bits).sum()
    return errs
if __name__=='__main__':
    # sanity: no PA, no channel -> r == s
    X=(rng.choice(qam,(M,N))+1j*rng.choice(qam,(M,N)))/np.sqrt(10); s=(X@Fn.conj().T).reshape(-1,order='F')
    for nm,p,a in [('RC',rcp(.22),.22),('mSRC',msrc(.22),.22),('DJ2',dj2(.22),.22)]:
        r,pp=txrx_pa(s,p,a,None); print(nm,'pass-through error',np.abs(r-s).max())
