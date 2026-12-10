"""Operating back-off = max(IBO needed for the BER target, IBO needed to meet an ACLR mask).
Filter family: RC(0.22) followed by a 3-tap partial-response pre-filter [b/2, 1, b/2] (spectrum x (1 + b cos 2 pi f T))."""
import numpy as np, time, sys
src=open('pr_test.py').read()
exec(src.split("cfgs=[(")[0])
B=[0.0,0.3,0.45]
cfgs=[(f'DFT-s PR b={b:+.2f}',1,shiftT(pr(b)/np.sqrt(1+b*b/2))) for b in B]
exec(src.split("def ctaps(p):")[1].join(["def ctaps(p):",""]) if False else "")
def ctaps(p):
    g=p[::L]; c=span; k=np.arange(len(g))-c; m=np.abs(g)>1e-3*np.abs(g).max(); return dict(zip(k[m],g[m]))
NRC=np.sqrt((shiftT(PL.rc_t(.22))**2).sum()/L)
def Cmat(p):
    C=np.zeros((M,M))
    for k,v in ctaps(p).items(): C+=v*np.eye(M,k=-k)
    return C*np.sqrt((p**2).sum()/L)/NRC
rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 7)
exec(src[src.index("def txrx("):src.index("ibos=[None]")].replace('return np.fft.ifft(Yf)[::L]*nrm, papr, y','return np.fft.ifft(Yf)[::L]*NRC, papr, y'))
ibos=[None]+list(np.arange(0,9.01,0.25)); F=int(sys.argv[1])
E=np.zeros((len(cfgs),len(ibos))); t0=time.time(); Cs=[Cmat(p) for _,_,p in cfgs]
for fr in range(F):
    bits=rng.integers(0,2,Md*N*4); d=mod(bits); X=np.zeros((M,N),complex); X[:Md,:]=d.reshape(Md,N)
    G=Gblocks(channel()); no=10**(-30/10); nz=np.sqrt(no/2)*(rng.standard_normal(NM)+1j*rng.standard_normal(NM))
    for ci,(nm,q,p) in enumerate(cfgs):
        s=(spread(X,q)@Fn.conj().T).reshape(-1,order='F'); Heff=[G[n]@Cs[ci] for n in range(N)]
        W=[np.linalg.solve(Heff[n].conj().T@Heff[n]+no*np.eye(M),Heff[n].conj().T) for n in range(N)]
        for ii,ibo in enumerate(ibos):
            r,_,_=txrx(s,p,ibo); rr=np.concatenate([G[n]@r[n*M:(n+1)*M] for n in range(N)])+nz
            S=np.stack([W[n]@rr[n*M:(n+1)*M] for n in range(N)],1)
            Xh=unspread(S@Fn,q); E[ci,ii]+=(demod(Xh[:Md,:].reshape(-1))!=bits).sum()
ber=E/(F*Md*N*4)
def req(xs,ys,target,decreasing=True):
    x=np.array(xs,float); y=np.array(ys,float)
    for i in range(len(x)-1):
        if y[i]>target>=y[i+1]: return x[i]+(target-y[i])*(x[i+1]-x[i])/(y[i+1]-y[i])
    return np.nan
aclr_ibo=np.arange(0,9.01,0.5)
def aclr_curve(q,p,Fa=100,a=.22):
    out=[]
    for ibo in aclr_ibo:
        S=0; r2=np.random.default_rng(99)
        for _ in range(Fa):
            X=(r2.choice(qam,(M,N))+1j*r2.choice(qam,(M,N)))/np.sqrt(10); s=(spread(X,q)@Fn.conj().T).reshape(-1,order='F')
            _,_,y=txrx(s,p,ibo); S=S+abs(np.fft.fft(y))**2
        f=np.fft.fftfreq(len(y),1/L); Bw=(1+a)/2
        out.append(10*np.log10(0.5*(S[(f>=Bw)&(f<3*Bw)].sum()+S[(f<=-Bw)&(f>-3*Bw)].sum())/S[np.abs(f)<Bw].sum()))
    return np.array(out)
print(f'{F} frames BER (LMMSE knows Tx ISI, 30 dB, Rapp p=2); ACLR 100 frames/point, same alpha=0.22 bands ({time.time()-t0:.0f}s)')
print(f'{"filter":18s} {"noPA":>8s} {"IBO_BER1e-2":>11s} {"IBO_BER3e-3":>11s} | {"IBO@-30":>7s} {"IBO@-35":>7s} {"IBO@-40":>7s} | op(1e-2,-30) op(1e-2,-35) op(3e-3,-35) op(3e-3,-40)')
for i,(nm,q,p) in enumerate(cfgs):
    lb=np.log10(np.maximum(ber[i,1:],1e-9)); b2=req(ibos[1:],lb,-2); b3=req(ibos[1:],lb,np.log10(3e-3))
    ac=aclr_curve(q,p); a30,a35,a40=[req(aclr_ibo,ac,m) for m in (-30,-35,-40)]
    op=lambda b,a: max(b,a)
    print(f'{nm:18s} {ber[i,0]:8.1e} {b2:11.2f} {b3:11.2f} | {a30:7.2f} {a35:7.2f} {a40:7.2f} | {op(b2,a30):10.2f} {op(b2,a35):12.2f} {op(b3,a35):12.2f} {op(b3,a40):12.2f}',flush=True)
