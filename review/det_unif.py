# Uniform g=1_[0,1], b~=1. Deterministic discretisation (Simpson), no eigen-identity used.
import numpy as np, sys
h=float(sys.argv[1]) if len(sys.argv)>1 else 0.005
a=0.05; s1=complex(1.3415602917869390,4.7490831484467805); s2=complex(0.05,9.4)
eta=a/(2*(abs(s1)+abs(s2))); print("h=",h,"eta=%.6e"%eta)
L=640.0; n=int(round(L/h))+1; x=np.arange(n)*h; m=int(round(1/h)); v=np.arange(m+1)*h
w=np.ones(m+1); w[1:-1:2]=4; w[2:-1:2]=2; w*=h/3
T=lambda z: np.convolve(np.concatenate([z,np.zeros(m)]),w[::-1],mode='valid')
flux=lambda z:(w*(1-v)*z[:m+1]).sum()
psi=lambda p,q:(p*np.exp(-p*x)-q*np.exp(-q*x)).real
f2=a*np.exp(-a*x)
laws={"f1":f2+eta*psi(s1,s2),"f2":f2,
      "c1 (s2->0.05+9.0i)":f2+eta*psi(s1,complex(0.05,9.0)),
      "c2 (Im s1 +1%)":f2+eta*psi(complex(s1.real,s1.imag*1.01),s2),
      "c3 (s1 at s0+1e-3)":f2+eta*psi(s1+1e-3,s2)}
for k_,f in laws.items(): print("%-20s min=%.2e mass=%.9f"%(k_,f.min(),np.trapezoid(f,x)))
K=40; P={}
for nm,f in laws.items():
    z=f.copy(); p=[]
    for k in range(K): p.append(flux(z)); z=T(z)
    P[nm]=np.array(p)
print("f2: P(K=1)=%.10f  (1-u(a)=%.10f)"%(P["f2"][0],1-(1-np.exp(-a))/a))
for nm in laws:
    if nm=="f2":continue
    d=P[nm]-P["f2"]; print("%-20s max_k|dP(K=k)|=%.3e  ratio to eta=%.2e  first: %s"%(nm,np.abs(d).max(),np.abs(d).max()/eta,np.array2string(d[:4],precision=2)))
dt=0.02; nt=int(30/dt); R={}
for nm,f in laws.items():
    if nm.startswith("c3"):continue
    z=f.copy(); fl=[flux(z)]; F=lambda q:T(q)-q
    for i in range(nt):
        k1=F(z);k2=F(z+dt/2*k1);k3=F(z+dt/2*k2);k4=F(z+dt*k3); z=z+dt/6*(k1+2*k2+2*k3+k4); fl.append(flux(z))
    R[nm]=np.array(fl)
for nm in R:
    if nm=="f2":continue
    print("RK4 PDE %-20s sup_{t<=30}|flux diff| = %.3e"%(nm,np.abs(R[nm]-R["f2"]).max()))
