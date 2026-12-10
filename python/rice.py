"""Rice level-crossing prediction of the OTFS PAPR CCDF for a non-stationary (cyclostationary) circular complex
Gaussian process y(t)=sum_k s_k p(t-k), versus Monte Carlo (16-QAM and Gaussian input).
ZP-OTFS M=64 N=16, 8 empty ZP rows (sigma_k^2 = 0), circular filtering over the frame, T=1.

Exact Rice rate of up-crossings of the envelope R=|y| at level u (y, y' jointly circular Gaussian, p real):
  P(t)=sum s2_k p^2(t-k),  D(t)=sum s2_k p'^2(t-k),  E[y' y*]=P'(t)/2 (real)
  y' = a y + e,  a=P'/(2P),  Var(e)=Pe=D-P'^2/(4P)
  R' | R=u ~ N(a u, Pe/2)
  nu_u(t) = f_R(u;t) E[(R')^+ | R=u],  f_R(u;t)=(2u/P) exp(-u^2/P),  E[(m+sZ)^+]=s phi(m/s)+m Phi(m/s)
  Pr{max_t |y|^2 > u^2} <= int nu_u dt (+ Pr{always above}),  asymptotically exact for large u.
"""
import numpy as np, json, sys, time
from scipy.stats import norm
from scipy.optimize import brentq
M,N,ZP=64,16,8; Md=M-ZP; NS=M*N; SPAN=8
sys.path.insert(0,'.')
import pulses as PL

def pulse_cont(H, Lf, span=SPAN, df=1e-4):
    """p(t), p'(t) on t=k/Lf, |t|<=span, from the frequency response H (T=1). Normalised p(0)=1."""
    t=np.arange(-span*Lf, span*Lf+1)/Lf; f=np.arange(-1.5,1.5,df); h=H(f)
    E=np.exp(2j*np.pi*np.outer(t,f))
    p=np.real(E@h)*df; dp=np.real(E@(2j*np.pi*f*h))*df
    return t,p/p[span*Lf],dp/p[span*Lf]

def gauss_pulse(bt,Lf,span=SPAN):
    t=np.arange(-span*Lf, span*Lf+1)/Lf; s=np.sqrt(np.log(2))/(2*np.pi*bt)
    p=np.exp(-t**2/(2*s**2)); return t,p,-t/s**2*p

def circ_conv_seq(s2, g, Lf):
    """sum_k s2_k g(t-k) on the circular grid t=j/Lf, j=0..NS*Lf-1; g sampled on t=-span..span."""
    n=NS*Lf; up=np.zeros(n); up[::Lf]=s2
    h=np.zeros(n); c=len(g)//2; h[:c+1]=g[c:]; h[-c:]=g[:c]
    return np.real(np.fft.ifft(np.fft.fft(up)*np.fft.fft(h)))

def s2_vec():
    s2=np.zeros(NS)
    for n in range(N): s2[n*M:n*M+Md]=1.0
    return s2

def rice_pred(t,p,dp,Lf,q=1e-3,drift=True):
    s2=s2_vec()
    P=circ_conv_seq(s2,p**2,Lf); D=circ_conv_seq(s2,dp**2,Lf); Pd=2*circ_conv_seq(s2,p*dp,Lf)
    Pbar=P.mean(); P=np.maximum(P,1e-300)
    Pe=np.maximum(D-Pd**2/(4*P),1e-300); sig=np.sqrt(Pe/2); a=Pd/(2*P) if drift else 0*P
    dt=1/Lf
    def EN(g):
        u=np.sqrt(g*Pbar); m=a*u
        fR=(2*u/P)*np.exp(-u**2/P)
        Ep=sig*norm.pdf(m/sig)+m*norm.cdf(m/sig)
        return np.sum(fR*Ep)*dt
    g=brentq(lambda g: EN(g)-q, 2, 60)
    v=P/Pbar; beta=np.sqrt(np.sum(Pe)/np.sum(P))/(2*np.pi)   # frame rms bandwidth (T=1)
    data=np.tile(np.r_[np.ones(Md*Lf),np.zeros(ZP*Lf)],N).astype(bool)
    # ripple measured in the interior of the data rows (away from the ZP edges)
    inner=np.zeros(NS*Lf,bool)
    for n in range(N): inner[(n*M+SPAN)*Lf:(n*M+Md-SPAN)*Lf]=True
    rip=10*np.log10(v[inner].max()/v[inner].min())
    return 10*np.log10(g), beta, rip

def mc(p, Lf, F, gaussian, seed=11, B=250, q=1e-3):
    rng=np.random.default_rng(seed); LEV=np.array([-3,-1,1,3])/np.sqrt(10); out=[]
    n=NS*Lf; h=np.zeros(n); c=len(p)//2; h[:c+1]=p[c:]; h[-c:]=p[:c]; Hf=np.fft.fft(h)
    for _ in range(F//B):
        if gaussian: D=(rng.standard_normal((B,Md,N))+1j*rng.standard_normal((B,Md,N)))/np.sqrt(2)
        else: D=rng.choice(LEV,(B,Md,N))+1j*rng.choice(LEV,(B,Md,N))
        X=np.zeros((B,M,N),complex); X[:,:Md,:]=D
        z=np.fft.ifft(X,axis=2)*np.sqrt(N); s=z.transpose(0,2,1).reshape(B,-1)
        up=np.zeros((B,n),complex); up[:,::Lf]=s
        y=np.fft.ifft(np.fft.fft(up,axis=1)*Hf[None,:],axis=1); P=np.abs(y)**2
        out.append(10*np.log10(P.max(1)/P.mean(1)))
    v=np.sort(np.concatenate(out)); k=len(v)*(1-q); s=np.sqrt(len(v)*q*(1-q))
    return float(v[int(round(k))]), float(v[int(np.floor(k-1.96*s))]), float(v[min(int(np.ceil(k+1.96*s)),len(v)-1)])

if __name__=='__main__':
    a=0.22; Lf=16; F=int(sys.argv[1]) if len(sys.argv)>1 else 20000
    lib={'sinc':PL.H_sinc(),'RC':PL.H_rc(a),'BTRC':PL.H_btrc(a),'farcsech':PL.H_farcsech(a),
         'MRC':PL.H_mrc_lam(a),'RC a=1':PL.H_rc(1.0)}
    res={}; t0=time.time()
    for name,H in list(lib.items())+[('Gauss BT0.3',None)]:
        if H is None: t,p,dp=gauss_pulse(0.3,Lf)
        else: t,p,dp=pulse_cont(H,Lf)
        g1,beta,rip=rice_pred(t,p,dp,Lf,drift=True); g0,_,_=rice_pred(t,p,dp,Lf,drift=False)
        t4=t[::Lf//4]; p4=p[::Lf//4]
        r={'rice':g1,'rice_nodrift':g0,'beta':beta,'ripple_dB':rip,
           'mc_gauss_L16':mc(p,Lf,F,True),'mc_qam_L16':mc(p,Lf,F,False),'mc_qam_L4':mc(p4,4,F,False)}
        res[name]=r
        print(f"{name:12s} beta={beta:.3f} ripple={rip:.2f}dB  Rice={g1:.2f} (no drift {g0:.2f}) | "
              f"MC Gauss L16 {r['mc_gauss_L16'][0]:.2f} | QAM L16 {r['mc_qam_L16'][0]:.2f} | QAM L4 {r['mc_qam_L4'][0]:.2f}  [{time.time()-t0:.0f}s]",flush=True)
    json.dump(res,open(f'rice_validation_F{F}.json','w'),indent=1)
