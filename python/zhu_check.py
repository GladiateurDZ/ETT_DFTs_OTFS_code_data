"""Why our DFT-s-OTFS (full spreading, single user) loses to OTFS with LMMSE, while Zhu et al. (2507.12210) report equal BER.
Same simulator as p4sim (EVA 500 km/h fractional Doppler, ZP-OTFS M=64 N=16, 16-QAM, per-slot exact LMMSE), no PA.
Cases:
 A full occupancy: OTFS vs DFT-s Q=1 (all 16 Doppler bins, one 16-point DFT) with LMMSE, and DFT-s Q=1 with LMMSE + hard PIC (nonlinear)
 B Zhu-like partial occupancy: the user uses 4 interleaved Doppler bins (q::4, K=4), other bins empty: OTFS vs DFT-s (4-point DFT)."""
import numpy as np, time
exec(open('p4sim.py').read().split("if __name__")[0])
rng=np.random.default_rng(31)
def slots_from_DD(X): return X@Fn.conj().T            # delay-time samples, column n = slot n
def lmmse_slot(Gn,r,no): return np.linalg.solve(Gn.conj().T@Gn+no*np.eye(M),Gn.conj().T@r)
def qam_hard(x):
    x=x*np.sqrt(10); f=lambda v: np.clip(2*np.round((v+3)/2)-3,-3,3); return (f(x.real)+1j*f(x.imag))/np.sqrt(10)
def pic(Gn,r,no,x0,it=3,mask=None):
    d=np.real(np.sum(np.abs(Gn)**2,0)); xt=qam_hard(x0)
    if mask is not None: xt=xt*mask
    for _ in range(it):
        z=Gn.conj().T@(r-Gn@xt)+d*xt; xh=z/d; xt=qam_hard(xh)
        if mask is not None: xt=xt*mask
    return xh
snrs=[10,15,20,25,30,35]; F=300
names=['A OTFS LMMSE','A DFT-s LMMSE','A DFT-s LMMSE+PIC','B OTFS 4 bins LMMSE','B DFT-s 4 bins LMMSE']
E=np.zeros((5,len(snrs))); nb=np.zeros(5); t0=time.time()
binsB=np.arange(0,N,4)
for f in range(F):
    gs=channel(); G=Gblocks(gs)
    bits=rng.integers(0,2,Md*N*4); d=mod(bits); X=np.zeros((M,N),complex); X[:Md,:]=d.reshape(Md,N)
    # B: only Md x 4 symbols on interleaved bins
    bitsB=bits[:Md*4*4]; dB=mod(bitsB).reshape(Md,4)
    XB_otfs=np.zeros((M,N),complex); XB_otfs[:Md,binsB]=dB
    XB_dfts=np.zeros((M,N),complex); XB_dfts[:Md,binsB]=np.fft.fft(dB,axis=1)/2
    S={'otfs':slots_from_DD(X),'dfts':slots_from_DD(spread(X,1)),'Bo':slots_from_DD(XB_otfs),'Bd':slots_from_DD(XB_dfts)}
    nz=(rng.standard_normal((M,N))+1j*rng.standard_normal((M,N)))/np.sqrt(2)
    for si,snr in enumerate(snrs):
        no=10**(-snr/10); out={}
        for key,s in S.items():
            R=np.stack([G[n]@s[:,n] for n in range(N)],1)+np.sqrt(no)*nz
            est=np.stack([lmmse_slot(G[n],R[:,n],no) for n in range(N)],1); out[key]=est
            if key=='dfts':
                out['dfts_pic']=np.stack([pic(G[n],R[:,n],no,est[:,n],mask=np.r_[np.ones(Md),np.zeros(M-Md)]) for n in range(N)],1)
        Xh=out['otfs']@Fn; E[0,si]+=(demod(Xh[:Md].reshape(-1))!=bits).sum()
        Xh=unspread(out['dfts']@Fn,1); E[1,si]+=(demod(Xh[:Md].reshape(-1))!=bits).sum()
        Xh=out['dfts_pic'];  E[2,si]+=(demod(Xh[:Md].reshape(-1))!=bits).sum()   # Q=1: slot samples = symbols
        Xh=out['Bo']@Fn; E[3,si]+=(demod(Xh[:Md][:,binsB].reshape(-1))!=bitsB).sum()
        Xh=out['Bd']@Fn; Xh=np.fft.ifft(Xh[:Md][:,binsB],axis=1)*2; E[4,si]+=(demod(Xh.reshape(-1))!=bitsB).sum()
nb[:3]=F*Md*N*4; nb[3:]=F*Md*4*4
print(f'{F} frames, {time.time()-t0:.0f}s, no PA; BER vs Es/N0 (dB) {snrs}')
for i,nm in enumerate(names): print(f'  {nm:24s}',' '.join(f'{v:.2e}' for v in E[i]/nb[i]), ' | errors@35dB',int(E[i,-1]))
# PAPR of case B (Nyquist-rate, no pulse) for context
v=[];w=[]
for _ in range(1000):
    dB=(rng.choice(qam,(Md,4))+1j*rng.choice(qam,(Md,4)))/np.sqrt(10)
    a=np.zeros((M,N),complex); a[:Md,binsB]=dB; b=np.zeros((M,N),complex); b[:Md,binsB]=np.fft.fft(dB,axis=1)/2
    for arr,lst in ((a,v),(b,w)):
        s=slots_from_DD(arr).reshape(-1,order='F'); P=abs(s[s!=0])**2 if False else abs(s)**2; lst.append(10*np.log10(P.max()/P.mean()))
print('case B Nyquist-rate PAPR@1e-3: OTFS 4 bins %.2f dB, DFT-s 4 bins %.2f dB'%(np.percentile(v,99.9),np.percentile(w,99.9)))
