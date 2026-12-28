# Usage: python3 verify_uniforme.py  (mpmath, numpy). Loi uniforme sur [0,1] : u(s)=(1-e^{-s})/s prend la meme valeur en deux points du demi-plan Re s>0.
from mpmath import mp, iv, mpf, mpc, exp, cos, sin, sqrt
import numpy as np
iv.dps=40; mp.dps=40
# --- certificat par arithmetique d'intervalles (Rouche) ---
s2=iv.mpc(iv.mpf(5)/100, iv.mpf(94)/10)                    # s2 = 0.05 + 9.4 i (exact)
s0=iv.mpc(iv.mpf('1.34156029'), iv.mpf('4.74908315'))      # centre du disque
U=lambda s:(1-iv.exp(-s))/s
dU=lambda s:(iv.exp(-s)*(s+1)-1)/(s*s)                     # u'(s)
F0=U(s0)-U(s2); d=dU(s0)
absup=lambda z: iv.sqrt(z.real**2+z.imag**2).b            # majorant de |z|
abslo=lambda z: iv.sqrt(z.real**2+z.imag**2).a            # minorant de |z|
eps=absup(F0); m=abslo(d); r=mpf(1)/1000; M=mpf(1)/3       # |u''(s)| <= int_0^1 v^2 dv = 1/3 pour Re s >= 0
print("|u(s0)-u(s2)| <=",eps); print("|u'(s0)| >=",m)
print("Rouche : m*r =",m*r," >  M*r^2/2 + eps =",M*r*r/2+eps)
assert m*r > M*r*r/2+eps
print("=> il existe un unique s1 avec |s1-s0|<1/1000 et u(s1)=u(s2) ; Re s1 > 1.34 > 0 et s1 != s2")
# --- valeurs numeriques et verification directe ---
from mpmath import findroot, quad
u=lambda s:(1-exp(-s))/s
S2=mpc('0.05','9.4'); S1=findroot(lambda s:u(s)-u(S2),mpc('1.34156029','4.74908315')); lam=u(S1)
print("s1 =",S1); print("valeur commune =",lam)
psi=lambda x: (S1*exp(-S1*x)-S2*exp(-S2*x)).real
flux=quad(lambda y: psi(y)*(1-y),[0,1]); print("int_0^1 psi(y)(1-y)dy =",flux," (doit valoir Re(lam-lam)=0)")
a=mpf('0.05'); eta=a/(2*(abs(S1)+abs(S2)))
mn=min(a*exp(-a*x)+eta*psi(x) for x in [mpf(k)/20 for k in range(4000)]); print("min f1 sur [0,200] :",mn); assert mn>0
# --- simulation par differences finies de (2.1), g uniforme sur [0,1], b=1 ---
dx=0.005; X=150.0; n=int(X/dx); xs=(np.arange(n)+0.5)*dx; K=int(1/dx)
def flux_curve(f0,T=8.0,dt=0.004):
    v=f0.copy(); out=[]
    def rhs(v):
        c=np.concatenate([[0.0],np.cumsum(np.concatenate([v,np.zeros(K)]))])*dx     # primitive aux bords de cellules
        return (c[K:K+n]+c[K+1:K+1+n]-c[0:n]-c[1:n+1])/2 - v                     # int_x^{x+1} v, moyenne des deux bords
    for step in range(int(T/dt)+1):
        if step%250==0: out.append(float((v[:K]*(1-xs[:K])).sum()*dx))
        k1=rhs(v); k2=rhs(v+dt/2*k1); k3=rhs(v+dt/2*k2); k4=rhs(v+dt*k3); v=v+dt/6*(k1+2*k2+2*k3+k4)
    return np.array(out)
A=0.05; E=float(eta); s1c=complex(S1); s2c=complex(S2)
F2=A*np.exp(-A*xs); P=(s1c*np.exp(-s1c*xs)-s2c*np.exp(-s2c*xs)).real
P3=(s1c*np.exp(-s1c*xs)-(s2c*1.02)*np.exp(-(s2c*1.02)*xs)).real
c2=flux_curve(F2); c1=flux_curve(F2+E*P); c3=flux_curve(F2+E*P3)
print("simulation: max |flux(f1)-flux(f2)| =",abs(c1-c2).max()," ; temoin (s2 decale de 2 %) :",abs(c3-c2).max()," ; flux typique :",c2.max())
