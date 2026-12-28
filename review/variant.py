# Robustness variant: g = p*1_[0,1] + (1-p)*triangular, p=0.2, so g(0)=0.2>0 (strict positivity at 0).
import numpy as np, math
a=0.1; p=0.2
u=lambda b:(1-np.exp(-complex(a,b)))/complex(a,b)
f=lambda b:u(b).real+p/(2*(1-p))
lo,hi=math.pi,4.49; assert f(lo)>0>f(hi)
for _ in range(200):
    mid=(lo+hi)/2
    if f(lo)*f(mid)<=0: hi=mid
    else: lo=mid
b=(lo+hi)/2; s=complex(a,b); lam=p*u(b)+(1-p)*u(b)**2; print("b=%.10f ghat=%r"%(b,lam))
eta=a/(2*abs(s)); h=0.01; n=32001; x=np.arange(n)*h; m=200; v=np.arange(m+1)*h
w=np.ones(m+1); w[1:-1:2]=4; w[2:-1:2]=2; w*=h/3
# uniform part has a jump at v=1: integrate it separately with Simpson on [0,1]
w1=np.zeros(m+1); w1[:101]=1; w1[1:100:2]=4; w1[2:100:2]=2; w1[:101]*=h/3
ker=p*w1+(1-p)*w*np.where(v<=1,v,2-v); print("int g=",ker.sum())
G=p*np.minimum(v,1)+(1-p)*np.where(v<=1,v**2/2,1-(2-v)**2/2)
T=lambda z: np.convolve(np.concatenate([z,np.zeros(m)]),ker[::-1],mode='valid')
# flux weight 1-G has a kink at 1 (even node) -> Simpson fine
flux=lambda z:(w*(1-G)*z[:m+1]).sum()
phi=lambda bb: np.exp(-a*x)*(bb*np.cos(bb*x)-a*np.sin(bb*x))
f2=a*np.exp(-a*x)
for nm,ff in (("f1",f2+eta*phi(b)),("control b*1.02",f2+eta*phi(1.02*b))):
    z=ff.copy(); y=f2.copy(); d=[]
    for k in range(200):
        d.append(flux(z)-flux(y)); z=T(z); y=T(y)
    print(nm,"min f=%.2e"%ff.min(),"max_k|P(K=k)-P_f2(K=k)|=%.3e"%np.abs(d).max())
