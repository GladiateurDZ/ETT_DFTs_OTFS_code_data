"""Decompose the Rice prediction into a bandwidth term and a ripple term.
flat reference: P(t), D(t) replaced by their one-symbol moving average (same rms bandwidth, same ZP envelope, no
ripple, no drift). ripple term = full Rice - flat; bandwidth term = flat(pulse) - flat(sinc)."""
import numpy as np, json
from scipy.stats import norm
from scipy.optimize import brentq
import rice as R, pulses as PL
Lf=16; q=1e-3
def movavg(x,Lf):  # circular mean over one symbol period
    k=np.ones(Lf)/Lf; X=np.fft.fft(x); K=np.fft.fft(np.r_[k,np.zeros(len(x)-Lf)])
    return np.real(np.fft.ifft(X*K))
def level(P,D,Pd,drift):
    Pbar=P.mean(); P=np.maximum(P,1e-300); Pe=np.maximum(D-Pd**2/(4*P),1e-300); sig=np.sqrt(Pe/2)
    a=Pd/(2*P) if drift else 0*P
    def EN(g):
        u=np.sqrt(g*Pbar); m=a*u
        with np.errstate(all='ignore'):
            Ep=sig*norm.pdf(m/sig)+m*norm.cdf(m/sig)
        return np.nansum((2*u/P)*np.exp(-u**2/P)*Ep)/Lf
    return brentq(lambda g: EN(g)-q,2,60)
s2=R.s2_vec(); a=0.22
lib={'sinc':PL.H_sinc(),'RC':PL.H_rc(a),'BTRC':PL.H_btrc(a),'farcsech':PL.H_farcsech(a),'LROLL':PL.H_lroll(a),
     'fsech':PL.H_fsech(a),'MRC':PL.H_mrc_lam(a),'RC a=0.5':PL.H_rc(0.5),'RC a=1':PL.H_rc(1.0)}
inner=np.zeros(R.NS*Lf,bool)
for n in range(R.N): inner[(n*R.M+R.SPAN)*Lf:(n*R.M+R.Md-R.SPAN)*Lf]=True
res={}; ref=None
for name,H in lib.items():
    t,p,dp=R.pulse_cont(H,Lf)
    P=R.circ_conv_seq(s2,p**2,Lf); D=R.circ_conv_seq(s2,dp**2,Lf); Pd=2*R.circ_conv_seq(s2,p*dp,Lf)
    gfull=level(P,D,Pd,True); gnd=level(P,D,Pd,False)
    Pf=movavg(P,Lf); Df=movavg(D,Lf); gflat=level(Pf,Df,0*Pf,False)
    if ref is None: ref=gflat
    v=P/P.mean(); kap=(D-Pd**2/(4*np.maximum(P,1e-300)))/np.maximum(P,1e-300)
    r=dict(full=10*np.log10(gfull),nodrift=10*np.log10(gnd),flat=10*np.log10(gflat),
           ripple_term=10*np.log10(gfull/gflat),drift_term=10*np.log10(gfull/gnd),bw_term=10*np.log10(gflat/ref),
           vmax_over_gamma=float(v.max()/gfull),kappa_var_dB=float(10*np.log10(kap[inner].max()/kap[inner].min())),
           ripple_dB=float(10*np.log10(v[inner].max()/v[inner].min())))
    res[name]=r
    print(f"{name:9s} full {r['full']:.3f} flat {r['flat']:.3f} | bw {r['bw_term']:+.3f} ripple {r['ripple_term']:+.3f} (drift {r['drift_term']:+.3f}) | ripple {r['ripple_dB']:.2f} dB, kappa var {r['kappa_var_dB']:.2f} dB, vmax/gamma {r['vmax_over_gamma']:.3f}")
json.dump(res,open('rice_decomp.json','w'),indent=1)
