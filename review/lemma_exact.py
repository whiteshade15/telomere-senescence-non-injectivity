# Certified check of the Lemma with exact rational arithmetic (Fractions), no floating point in the bounds.
from fractions import Fraction as Fr
import math
class C:
    def __init__(s,re,im=Fr(0)): s.re=Fr(re); s.im=Fr(im)
    def __add__(s,o): return C(s.re+o.re,s.im+o.im)
    def __sub__(s,o): return C(s.re-o.re,s.im-o.im)
    def __mul__(s,o): return C(s.re*o.re-s.im*o.im,s.re*o.im+s.im*o.re)
    def __truediv__(s,o):
        d=o.re**2+o.im**2; return C((s.re*o.re+s.im*o.im)/d,(s.im*o.re-s.re*o.im)/d)
    def abs2(s): return s.re**2+s.im**2
def sqrt_up(q,prec=10**30):   # rational upper bound of sqrt(q)
    n=math.isqrt((q.numerator*prec*prec)//q.denominator)+1; return Fr(n,prec)
def sqrt_dn(q,prec=10**30):
    n=math.isqrt((q.numerator*prec*prec)//q.denominator); return Fr(n,prec)
def rnd(z,D=10**40):  # round to denominators D; returns rounded value and error bound
    r=C(Fr(round(z.re*D),D),Fr(round(z.im*D),D)); return r,Fr(2,D)
def exp_neg(s,N=90):
    # e^{-s} = sum_{n<=N} (-s)^n/n! + R, |R| <= |s|^{N+1}/(N+1)! * 1/(1-|s|/(N+2))
    t=C(1); acc=C(1); ms=C(-s.re,-s.im)
    for n in range(1,N+1):
        t=t*ms; t=C(t.re/n,t.im/n); acc=acc+t
    A=sqrt_up(s.abs2()); R=A**(N+1)/math.factorial(N+1)/(1-A/(N+2))
    return acc,R          # exact partial sum, rigorous radius
def u(s):
    e,R=exp_neg(s); return (C(1)-e)/s, R/sqrt_dn(s.abs2())
def du(s):   # u'(s) = (e^{-s}(s+1)-1)/s^2
    e,R=exp_neg(s); sp=C(s.re+1,s.im)
    return (e*sp-C(1))/(s*s), R*sqrt_up(sp.abs2())/s.abs2()
s0=C(Fr("1.34156029"),Fr("4.74908315")); s2=C(Fr("0.05"),Fr("9.4"))
u0,r0=u(s0); u2,r2=u(s2); d,rd=du(s0)
eps=sqrt_up((u0-u2).abs2())+r0+r2
m=sqrt_dn(d.abs2())-rd
print("series radii: %.2e %.2e %.2e"%(r0,r2,rd))
print("|u(s0)-u(s2)| <= %.6e"%eps)
print("|u'(s0)|      >= %.10f"%m)
print("u(s2) ~ %.10f %+.10f i"%(u2.re,u2.im))
r=Fr(1,1000)
lhs=r*r/6+eps; rhs=m*r
print("Rouche: r^2/6+eps = %.6e  <  m r = %.6e : %s"%(lhs,rhs,lhs<rhs))
print("claimed eps 2.3e-10 ok:",eps<=Fr("2.3e-10")," claimed m 0.0950 ok:",m>=Fr("0.0950"))
print("disc in Re s>0:",s0.re-r>0,"; s2 outside disc:",(s0-s2).abs2()>r*r)
# smallest admissible radius / largest: uniqueness region
print("Rouche also holds for r in [%.3e, %.3f)"%(float(eps/m)*1.0001, float(6*m)*0.999))
