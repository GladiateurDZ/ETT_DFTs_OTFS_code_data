import numpy as np
rng=np.random.default_rng(5); L=4; span=8
t=np.arange(-span*L,span*L+1)/L
def rcp(a):
    den=1-(2*a*t)**2
    with np.errstate(all='ignore'): p=np.sinc(t)*np.cos(np.pi*a*t)/den
    s=abs(den)<1e-12; p[s]=np.pi/4*np.sinc(1/(2*a)); return p
def msrc(a,b=1):
    num=1-2*np.cos(np.pi*a*t); den=(3*a*t)**2-1
    with np.errstate(all='ignore'): p=np.sinc(b*t)*num/den
    s=abs(den)<1e-12; p[s]=np.sinc(b*t[s])*np.pi*np.sqrt(3)/6; p[t==0]=1; return p
def dj2(a,b=1): return np.sinc(b*t)*np.cos(np.pi*a*t)
qam=np.array([-3,-1,1,3])
M,N=64,16
def spread(X,Q):
    K=N//Q; Y=np.zeros_like(X)
    for q in range(Q):
        idx=np.arange(q,N,Q); Y[:,idx]=np.fft.fft(X[:,idx],axis=1)/np.sqrt(K)
    return Y
def tx(X,p):
    s=(np.fft.ifft(X,axis=1)*np.sqrt(N)).reshape(-1,order='F')
    up=np.zeros(M*N*L,complex); up[::L]=s
    pn=p/np.sqrt((p**2).sum()/L)
    y=np.convolve(np.r_[up[-span*L:],up,up[:span*L]],pn,'valid') # circular-ish: ignore frame edges
    return y
F=2000
for name,p in [('RC a=.22',rcp(.22)),('mSRC a=.22',msrc(.22)),('DJ2 a=.22',dj2(.22)),('RC a=.5',rcp(.5)),('mSRC a=.5',msrc(.5)),('DJ2 a=.5',dj2(.5)),('RC a=1',rcp(1))]:
    row=[]
    for Q in [16,4,2,1]:
        v=[]
        for _ in range(F):
            X=(rng.choice(qam,(M,N))+1j*rng.choice(qam,(M,N)))/np.sqrt(10)
            y=tx(spread(X,Q),p); P=abs(y)**2; v.append(10*np.log10(P.max()/P.mean()))
        row.append(np.percentile(v,99.9))
    print(f'{name:11s} PAPR(1e-3) Q=16(OTFS) {row[0]:5.2f} | Q=4 {row[1]:5.2f} | Q=2 {row[2]:5.2f} | Q=1 (full DFT-s) {row[3]:5.2f}')
