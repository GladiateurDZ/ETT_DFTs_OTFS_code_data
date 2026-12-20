import numpy as np, json, time
exec(open('p4sim_rx061.py').read().split("if __name__")[0])       # simulator of Paper 4 pilot (defines t with span 8, L=4)
import pulses as PL
from design import pulse as newpulse
D22=json.load(open('design_a0.22.json')); D5=json.load(open('design_a0.5.json'))
C=[('DFT-s RC .22',1,PL.rc_t(.22),.22),('DFT-s BTRC .22',1,PL.from_H(PL.H_btrc(.22)),.22),('DFT-s farcsech .22',1,PL.from_H(PL.H_farcsech(.22)),.22),
   ('DFT-s NEW-50 .22',1,newpulse(D22['-50'],.22),.22),('DFT-s RC .5',1,PL.rc_t(.5),.5),('DFT-s NEW-55 .5',1,newpulse(D5['-55'],.5),.5),
   ('OTFS RC .22',16,PL.rc_t(.22),.22)]
assert np.allclose(PL.t,t)
rng=np.random.default_rng(91)
ibos=[None]+list(np.arange(0,8.5,0.5)); F=400; E=np.zeros((len(C),len(ibos))); t0=time.time()
for f in range(F): E+=frame([(q,p,a) for _,q,p,a in C],ibos,30)
ber=E/(F*Md*N*4)
def req(b,target):
    x=np.array(ibos[1:],float); y=np.log10(np.maximum(b[1:],1e-9)); lt=np.log10(target)
    for i in range(len(x)-1):
        if y[i]>lt>=y[i+1]: return x[i]+(lt-y[i])*(x[i+1]-x[i])/(y[i+1]-y[i])
    return np.nan
# post-PA ACLR (adjacent band of width (1+a)/T), IBO 2 and 4 dB, 150 frames
def post_aclr(q,p,a,ibo,F=150):
    S=0
    for _ in range(F):
        X=(rng.choice(qam,(M,N))+1j*rng.choice(qam,(M,N)))/np.sqrt(10); s=(spread(X,q)@Fn.conj().T).reshape(-1,order='F')
        n=len(s); up=np.zeros(n*L,complex); up[::L]=s; h=np.zeros(n*L); c=len(p)//2; h[:c+1]=p[c:]; h[-c:]=p[:c]
        y=np.fft.ifft(np.fft.fft(up)*np.fft.fft(h)); y=rapp(y,ibo); S=S+abs(np.fft.fft(y))**2
    f=np.fft.fftfreq(n*L,1/L); Bw=(1+a)/2
    return 10*np.log10(0.5*(S[(f>=Bw)&(f<3*Bw)].sum()+S[(f<=-Bw)&(f>-3*Bw)].sum())/S[np.abs(f)<Bw].sum())
print(f'RX LPF |f|<(1+a)/2T; {F} frames, uncoded LMMSE, Es/N0 30 dB, Rapp p=2, EVA 500 km/h ({time.time()-t0:.0f}s)')
for i,(nm,q,p,a) in enumerate(C):
    print(f'  {nm:20s} noPA {ber[i,0]:.1e} | IBO@1e-2 {req(ber[i],1e-2):.2f} | IBO@3e-3 {req(ber[i],3e-3):.2f} | ACLR after PA: IBO2 {post_aclr(q,p,a,2):6.1f}  IBO4 {post_aclr(q,p,a,4):6.1f}',flush=True)
