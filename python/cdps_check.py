"""Reproduce Tiwari & Das (Electron. Lett. 2020, arXiv 1910.10457): CDPS-OTFS vs RPS-OTFS, and compare with
Nyquist (RC) pulse-shaped OTFS. 4-QAM, L=4 oversampling, PAPR at CCDF 1e-3.
RPS-OTFS : ISFFT -> per-slot OFDM with M subcarriers and a rectangular pulse (oversampled by zero-padded IFFT).
CDPS-OTFS: circulant Dirichlet pulse over the whole frame = periodic band-limited (brick-wall) interpolation of the
           delay-time samples (DD -> N-point IDFT over Doppler).
RC-OTFS  : the same delay-time samples with an RC(0.22) pulse (our Paper 4 transmitter)."""
import numpy as np, sys
from pulses import rc_t, L
M,N,F=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); rng=np.random.default_rng(5)
q=np.array([1,-1])
def papr(y): P=abs(y)**2; return 10*np.log10(P.max()/P.mean())
R={'RPS (rect, per-slot OFDM)':[],'CDPS (circulant Dirichlet)':[],'RC 0.22 (Nyquist pulse)':[]}
p=rc_t(.22)
for _ in range(F):
    X=(rng.choice(q,(M,N))+1j*rng.choice(q,(M,N)))/np.sqrt(2)          # DD grid, delay x Doppler
    # RPS: TF symbols = ISFFT; slot n = OFDM symbol over M subcarriers, oversampled L times
    Xtf=np.fft.fft(np.fft.ifft(X,axis=1)*np.sqrt(N),axis=0)/np.sqrt(M)    # M subcarriers x N slots
    y=[]
    for n in range(N):
        Z=np.zeros(M*L,complex); Z[:M//2]=Xtf[:M//2,n]; Z[-M//2:]=Xtf[M//2:,n]; y.append(np.fft.ifft(Z))
    R['RPS (rect, per-slot OFDM)'].append(papr(np.concatenate(y)))
    s=(np.fft.ifft(X,axis=1)*np.sqrt(N)).reshape(-1,order='F')         # delay-time samples
    S=np.fft.fft(s); n_=len(s); Z=np.zeros(n_*L,complex); Z[:n_//2]=S[:n_//2]; Z[-n_//2:]=S[n_//2:]
    R['CDPS (circulant Dirichlet)'].append(papr(np.fft.ifft(Z)))
    up=np.zeros(n_*L,complex); up[::L]=s; h=np.zeros(n_*L); c=len(p)//2; h[:c+1]=p[c:]; h[-c:]=p[:c]
    R['RC 0.22 (Nyquist pulse)'].append(papr(np.fft.ifft(np.fft.fft(up)*np.fft.fft(h))))
print(f'M={M}, N={N}, 4-QAM, L={L}, {F} frames: PAPR (dB) at CCDF 1e-2 / 1e-3')
for k,v in R.items(): print(f'  {k:28s} {np.percentile(v,99):6.2f} / {np.percentile(v,99.9):6.2f}')
