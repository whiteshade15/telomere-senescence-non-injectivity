# Usage: python3 verify.py   (mpmath). Contre-exemple a l'injectivite de Psi pour la densite triangulaire sur [0,2].
from mpmath import mp, mpf, mpc, exp, sin, cos, quad, findroot, re, im, sqrt
mp.dps=40
g=lambda v: v if v<=1 else (2-v if v<=2 else mpf(0))          # densite triangulaire = uniforme * uniforme
G=lambda y: y*y/2 if y<=1 else (1-(2-y)**2/2 if y<=2 else mpf(1))
gu=lambda s: (1-exp(-s))/s                                   # transformee de Laplace de l'uniforme sur [0,1]
a=mpf(1)/10
h=lambda b: re(gu(mpc(a,b)))
print("Re gu(a+ib) en b=pi :",h(mp.pi)," en b=3pi/2 :",h(3*mp.pi/2))
assert h(3*mp.pi/2)<0<h(mp.pi)
b=findroot(h,3.3); s=mpc(a,b); lam=gu(s)**2
print("a =",a," b =",b); print("lambda = g^(s) =",lam)
assert abs(im(lam))<mpf(10)**-30 and re(lam)<0
lam=re(lam)
phi=lambda x: exp(-a*x)*(b*cos(b*x)-a*sin(b*x))             # phi = Im(s e^{-s x})
# 1) T phi = lambda phi
err=max(abs(quad(lambda v: phi(x+v)*g(v),[0,1,2])-lam*phi(x)) for x in [mpf(0),mpf('0.37'),mpf(1),mpf('2.5'),mpf(7),mpf(30)])
print("max |T phi - lambda phi| :",err); assert err<mpf(10)**-25
# 2) flux nul et masse nulle
flux=quad(lambda y: phi(y)*(1-G(y)),[0,1,2])
from mpmath import diff
mass=max(abs(diff(lambda x: exp(-a*x)*sin(b*x),x)-phi(x)) for x in [mpf('0.3'),mpf(2),mpf(11)])   # phi = (e^{-ax} sin bx)' donc int_0^inf phi = 0
print("int phi (1-G) =",flux," ; max |phi - (e^{-ax} sin bx)'| =",mass); assert abs(flux)<mpf(10)**-25 and abs(mass)<mpf(10)**-20
# 3) deux densites differentes
eta=a/(2*sqrt(a*a+b*b)); f2=lambda x: a*exp(-a*x); f1=lambda x: f2(x)+eta*phi(x)
m=min(f1(mpf(k)/50) for k in range(0,5000)); print("min f1 sur [0,100] :",m); assert m>0
print("f1(1)-f2(1) =",f1(1)-f2(1))
# 4) simulation directe de (2.1) par differences finies (double precision), comparaison des flux
import numpy as np
dx=0.01; X=60.0; n=int(X/dx); xs=(np.arange(n)+0.5)*dx; K=int(2/dx)
vs=(np.arange(K)+0.5)*dx; gw=np.where(vs<=1,vs,2-vs)*dx; gw/=gw.sum()
Gc=np.array([float(G(mpf(y))) for y in xs[:K]])
def flux_curve(f0,T=6.0,dt=0.002):
    u=f0.copy(); out=[]
    def rhs(u):
        up=np.concatenate([u,np.zeros(K+1)]); Tu=sum(gw[j]*0.5*(up[j:j+n]+up[j+1:j+1+n]) for j in range(K)); return Tu-u
    for step in range(int(T/dt)+1):
        if step%500==0: out.append(float((u[:K]*(1-Gc)).sum()*dx))
        k1=rhs(u); k2=rhs(u+dt/2*k1); k3=rhs(u+dt/2*k2); k4=rhs(u+dt*k3); u=u+dt/6*(k1+2*k2+2*k3+k4)
    return np.array(out)
A=float(a); B=float(b); E=float(eta)
F2=A*np.exp(-A*xs); F1=F2+E*np.exp(-A*xs)*(B*np.cos(B*xs)-A*np.sin(B*xs)); F3=F2+E*np.exp(-A*xs)*np.cos(1.3*xs)*A
c1,c2,c3=flux_curve(F1),flux_curve(F2),flux_curve(F3)
print("simulation: max |flux(f1)-flux(f2)| =",abs(c1-c2).max()," ; temoin (autre perturbation) :",abs(c3-c2).max()," ; flux typique :",c2.max())
