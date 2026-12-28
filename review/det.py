# Independent deterministic check: discretise the PDE (2.1) for triangular g, b~=1.
# No eigenfunction identity is used: T is applied by Simpson quadrature on a grid.
import numpy as np, math
a=0.1
# root of Re u(a+ib)=0 by bisection (own computation)
def reu(b):
    s=complex(a,b); return ((1-np.exp(-s))/s).real
lo,hi=math.pi,1.5*math.pi
for _ in range(200):
    mid=(lo+hi)/2
    if reu(lo)*reu(mid)<=0: hi=mid
    else: lo=mid
b=(lo+hi)/2; s=complex(a,b); lam=((1-np.exp(-s))/s)**2
print("b=%.12f  ghat(s)=%r"%(b,lam))
eta=a/(2*abs(s))
h=0.01; L=320.0; n=int(round(L/h))+1; x=np.arange(n)*h
m=int(round(2/h))  # 200 intervals on [0,2]
v=np.arange(m+1)*h
g=np.where(v<=1,v,2-v)
w=np.ones(m+1); w[1:-1:2]=4; w[2:-1:2]=2; w*=h/3
print("int g =",(w*g).sum())
G=np.where(v<=1,v**2/2,1-(2-v)**2/2)
ker=w*g
def T(u):
    # (Tu)(x_i)=sum_j ker_j u(x_{i+j}); zero beyond L (tail ~ e^{-32})
    return np.convolve(np.concatenate([u,np.zeros(m)]),ker[::-1],mode='valid')
def flux(u): return (w*(1-G)*u[:m+1]).sum()
def phi(bb): return np.exp(-a*x)*(bb*np.cos(bb*x)-a*np.sin(bb*x))
f2=a*np.exp(-a*x); f1=f2+eta*phi(b); bc=2.5; f3=f2+eta*phi(bc)   # control: same eta, other frequency
f4=f2+eta*phi(b*1.02)                                            # control 2: b detuned by 2%
for name,f in (("f1",f1),("f2",f2),("f3",f3),("f4",f4)):
    print(name,"min=%.3e"%f.min(),"mass(trapz)=%.10f"%(np.trapezoid(f,x)))
# (A) law of the number of divisions K: P(K=k+1)=flux(T^k f)
K=300
pk={}
for name,f in (("f1",f1),("f2",f2),("f3",f3),("f4",f4)):
    u=f.copy(); p=[]
    for k in range(K):
        p.append(flux(u)); u=T(u)
    pk[name]=np.array(p)
    print(name,"sum_k P(K=k)=%.10f"%pk[name].sum())
for nm in ("f1","f3","f4"):
    d=pk[nm]-pk["f2"]
    print("max_k |P_%s(K=k)-P_f2(K=k)| = %.3e   (k=1..5: %s)"%(nm,np.abs(d).max(),np.array2string(d[:5],precision=3)))
print("TV distance of K: f1 vs f2 %.3e ; f3 vs f2 %.3e ; f4 vs f2 %.3e"%tuple(0.5*np.abs(pk[q]-pk["f2"]).sum() for q in("f1","f3","f4")))
# geometric check for f2 (independent consequence): ratio p_{k+1}/p_k
print("f2: P(K=1)=%.10f, ratio p2/p1=%.10f"%(pk["f2"][0],pk["f2"][1]/pk["f2"][0]))
# (B) direct time stepping of the PDE with RK4, b~=1, flux n_d(t)
dt=0.02; nt=int(40/dt)
res={}
for name,f in (("f1",f1),("f2",f2),("f3",f3),("f4",f4)):
    u=f.copy(); fl=[flux(u)]
    F=lambda z: T(z)-z
    for i in range(nt):
        k1=F(u);k2=F(u+dt/2*k1);k3=F(u+dt/2*k2);k4=F(u+dt*k3)
        u=u+dt/6*(k1+2*k2+2*k3+k4); fl.append(flux(u))
    res[name]=np.array(fl)
for nm in ("f1","f3","f4"):
    d=res[nm]-res["f2"]
    print("RK4 PDE: sup_{t<=40}|n_d[%s](t)-n_d[f2](t)| = %.3e ; L1 diff = %.3e"%(nm,np.abs(d).max(),np.abs(d).sum()*dt))
print("n_d[f2](0)=%.8f  n_d[f2](10)=%.8f"%(res["f2"][0],res["f2"][int(10/dt)]))
# refinement indicator: same with h doubled is run via env var? (kept simple) 
