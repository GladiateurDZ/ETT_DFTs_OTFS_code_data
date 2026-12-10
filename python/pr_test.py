"""Method 2: non-Nyquist transmit filters (partial response / FDSS-like / Gaussian). The Tx pulse is delayed by 1T so
its ISI taps g = p(kT), k = 0..2, are causal and stay inside the slot ZP; the LMMSE equaliser uses H_eff = G_n C.
Fair spectrum check: post-PA ACLR measured on the SAME adjacent bands for all filters (alpha = 0.22 allocation)."""
import numpy as np, time, sys
exec(open('p4sim.py').read().split("if __name__")[0])
import pulses as PL
assert np.allclose(PL.t,t)
def shiftT(p): return np.r_[np.zeros(L),p[:-L]]          # delay by one symbol
def pr(beta,a=.22):  # RC(t) + beta/2 [RC(t-T)+RC(t+T)]  (spectrum H_RC(f)(1+beta cos 2 pi f T))
    rc=PL.rc_t(a); return rc+beta/2*(np.r_[np.zeros(L),rc[:-L]]+np.r_[rc[L:],np.zeros(L)])
cfgs=[('DFT-s RC .22 (Nyquist)',1,PL.rc_t(.22)),('DFT-s PR beta=-0.3',1,pr(-.3)),('DFT-s PR beta=+0.3',1,pr(.3)),
      ('DFT-s PR beta=-0.6',1,pr(-.6)),('DFT-s Gaussian BT0.5',1,PL.gauss_t(.5)),('DFT-s Gaussian BT0.3',1,PL.gauss_t(.3)),
      ('OTFS RC .22',16,PL.rc_t(.22))]
cfgs=[(nm,q,shiftT(p)) for nm,q,p in cfgs]
def ctaps(p):
    g=p[::L]; c=span  # index of t=0 sample in the symbol-rate grid; after shift the response starts at k=c
    k=np.arange(len(g))-c; m=np.abs(g)>1e-3*np.abs(g).max(); return dict(zip(k[m],g[m]))
for nm,q,p in cfgs:
    tp=ctaps(p); assert min(tp)>=0 and max(tp)<=2, (nm,tp)
def Cmat(p):
    C=np.zeros((M,M)); 
    for k,v in ctaps(p).items(): C+=v*np.eye(M,k=-k)
    return C
rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 5)
def txrx(s,p,ibo,pa_p=2):
    n=len(s); up=np.zeros(n*L,complex); up[::L]=s; h=np.zeros(n*L); c=len(p)//2; h[:c+1]=p[c:]; h[-c:]=p[:c]
    nrm=np.sqrt((p**2).sum()/L); y=np.fft.ifft(np.fft.fft(up)*np.fft.fft(h/nrm))
    papr=10*np.log10((abs(y)**2).max()/(abs(y)**2).mean())
    if ibo is not None: A=np.sqrt(10**(ibo/10)*np.mean(abs(y)**2)); y=y/(1+(abs(y)/A)**(2*pa_p))**(1/(2*pa_p))
    Yf=np.fft.fft(y); f=np.fft.fftfreq(n*L,1/L); Yf[np.abs(f)>1.0]=0
    return np.fft.ifft(Yf)[::L]*nrm, papr, y
ibos=[None]+list(np.arange(0,9.5,0.5)); F=int(sys.argv[1]) if len(sys.argv)>1 else 300
E=np.zeros((len(cfgs),len(ibos))); PP=[[] for _ in cfgs]; t0=time.time(); Cs=[Cmat(p) for _,_,p in cfgs]
for fr in range(F):
    bits=rng.integers(0,2,Md*N*4); d=mod(bits); X=np.zeros((M,N),complex); X[:Md,:]=d.reshape(Md,N)
    G=Gblocks(channel()); no=10**(-30/10); nz=np.sqrt(no/2)*(rng.standard_normal(NM)+1j*rng.standard_normal(NM))
    for ci,(nm,q,p) in enumerate(cfgs):
        s=(spread(X,q)@Fn.conj().T).reshape(-1,order='F'); Heff=[G[n]@Cs[ci] for n in range(N)]
        for ii,ibo in enumerate(ibos):
            r,papr,_=txrx(s,p,ibo)
            if ibo is None: PP[ci].append(papr)
            rr=np.concatenate([G[n]@r[n*M:(n+1)*M] for n in range(N)])+nz
            S=np.stack([np.linalg.solve(Heff[n].conj().T@Heff[n]+no*np.eye(M),Heff[n].conj().T@rr[n*M:(n+1)*M]) for n in range(N)],1)
            Xh=unspread(S@Fn,q); E[ci,ii]+=(demod(Xh[:Md,:].reshape(-1))!=bits).sum()
ber=E/(F*Md*N*4)
def req(b,target):
    x=np.array(ibos[1:],float); y=np.log10(np.maximum(b[1:],1e-9)); lt=np.log10(target)
    for i in range(len(x)-1):
        if y[i]>lt>=y[i+1]: return x[i]+(lt-y[i])*(x[i+1]-x[i])/(y[i+1]-y[i])
    return np.nan
def post_aclr(q,p,ibo,F=120,a=.22):
    S=0
    for _ in range(F):
        X=(rng.choice(qam,(M,N))+1j*rng.choice(qam,(M,N)))/np.sqrt(10); s=(spread(X,q)@Fn.conj().T).reshape(-1,order='F')
        _,_,y=txrx(s,p,ibo); S=S+abs(np.fft.fft(y))**2
    f=np.fft.fftfreq(len(y),1/L); Bw=(1+a)/2
    return 10*np.log10(0.5*(S[(f>=Bw)&(f<3*Bw)].sum()+S[(f<=-Bw)&(f>-3*Bw)].sum())/S[np.abs(f)<Bw].sum())
print(f'{F} frames, uncoded LMMSE (knows the Tx ISI), Es/N0 30 dB, Rapp p=2 ({time.time()-t0:.0f}s)')
for i,(nm,q,p) in enumerate(cfgs):
    print(f'  {nm:24s} taps {np.round(list(ctaps(p).values()),3).tolist()} PAPR(1e-2) {np.percentile(PP[i],99):5.2f} noPA {ber[i,0]:.1e} | IBO@1e-2 {req(ber[i],1e-2):.2f} | IBO@3e-3 {req(ber[i],3e-3):.2f} | ACLR(a=.22 band) noPA {post_aclr(q,p,None) if False else post_aclr(q,p,30):6.1f} IBO2 {post_aclr(q,p,2):6.1f} IBO4 {post_aclr(q,p,4):6.1f}',flush=True)
