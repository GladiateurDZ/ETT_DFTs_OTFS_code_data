"""Pulse library built from frequency responses (normalized: T=1, B=1/2). Nyquist roll-off pairs are built with the
standard 'flipped' symmetry H(B-x)+H(B+x)=1; each shaping constant is fixed by H(B)=1/2 (verified numerically)."""
import numpy as np
L=4; SPAN=8
t=np.arange(-SPAN*L,SPAN*L+1)/L
B=0.5
def _shape(g, a):
    """g: inner roll-off function on u in [0,1] (u=0 at band edge B(1-a), u=1 at B), g(0)=1, g(1)=1/2."""
    def H(f):
        f=np.abs(f); h=np.zeros_like(f); lo=B*(1-a); hi=B*(1+a)
        h[f<=lo]=1
        m=(f>lo)&(f<=B); h[m]=g((f[m]-lo)/(a*B))
        m=(f>B)&(f<hi); h[m]=1-g((hi-f[m])/(a*B))
        return h
    return H
def H_rc(a):    return _shape(lambda u: 0.5*(1+np.cos(np.pi*u/2)) , a)           # = RC
def H_lroll(a): return _shape(lambda u: 1-u/2, a)
def H_btrc(a):  return _shape(lambda u: np.exp(-np.log(2)*u), a)              # Beaulieu 2001 / fexp (Assalini-Tonello) same form
def H_fsech(a): k=np.log(2+np.sqrt(3)); return _shape(lambda u: 1/np.cosh(k*u), a)
def H_farcsech(a):
    k=np.log(2+np.sqrt(3))
    def g(u):  # 1 - arcsech(v)/(2*k) with v from 1 (u=0) to 1/2 (u=1): v = 1 - u/2
        v=np.clip(1-u/2,1e-12,1); return 1-np.arccosh(1/v)/(2*k)
    return _shape(g,a)
def H_mrc_lam(a):  # Lam et al. 2006 MRC (normalized f in 1/T): 1 in passband, cos^2(pi f/2) in roll-off band
    def H(f):
        f=np.abs(f); h=np.zeros_like(f); h[f<=(1-a)/2]=1; m=(f>(1-a)/2)&(f<=(1+a)/2); h[m]=np.cos(np.pi*f[m]/2)**2; return h
    return H
def H_sinc(a=0): return lambda f: (np.abs(f)<=0.5).astype(float)
def from_H(H, df=2e-4):
    f=np.arange(-1.5,1.5,df); h=H(f)
    p=np.real(np.exp(2j*np.pi*np.outer(t,f))@h)*df; return p/p[SPAN*L]
def rc_t(a):
    den=1-(2*a*t)**2
    with np.errstate(all='ignore'): p=np.sinc(t)*np.cos(np.pi*a*t)/den
    s=abs(den)<1e-12; p[s]=np.pi/4*np.sinc(1/(2*a)); return p
def msrc_t(a):
    num=1-2*np.cos(np.pi*a*t); den=(3*a*t)**2-1
    with np.errstate(all='ignore'): p=np.sinc(t)*num/den
    s=abs(den)<1e-12; p[s]=np.sinc(t[s])*np.pi*np.sqrt(3)/6; p[t==0]=1; return p
def dj2_t(a): return np.sinc(t)*np.cos(np.pi*a*t)
def gauss_t(bt=0.3):  # GMSK-type Gaussian (not Nyquist), BT product
    s=np.sqrt(np.log(2))/(2*np.pi*bt); return np.exp(-t**2/(2*s**2))
def rect_t(): return ((t>-0.5)&(t<=0.5)).astype(float)
def library(a):
    return {f'sinc / Dirichlet (a=0)':from_H(H_sinc()), f'RC':rc_t(a), f'RC (from H)':from_H(H_rc(a)),
            'mSRC':msrc_t(a), 'DJ2':dj2_t(a), 'BTRC = fexp':from_H(H_btrc(a)), 'fsech':from_H(H_fsech(a)),
            'farcsech':from_H(H_farcsech(a)), 'LROLL (linear)':from_H(H_lroll(a)), 'MRC (Lam 2006)':from_H(H_mrc_lam(a)),
            'Gaussian BT=0.3 (non-Nyquist)':gauss_t(0.3), 'Rect / ZOH':rect_t()}
