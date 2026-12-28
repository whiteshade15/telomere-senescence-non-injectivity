# second certified check with mpmath interval arithmetic + Newton refinement of s1
from mpmath import iv, mp, mpf, mpc, exp, findroot
iv.dps=40; mp.dps=30
def U(s): return (1-iv.exp(-s))/s
def dU(s): return (iv.exp(-s)*(s+1)-1)/s**2
s0=iv.mpc(iv.mpf('1.34156029'),iv.mpf('4.74908315')); s2=iv.mpc(iv.mpf('0.05'),iv.mpf('9.4'))
F=U(s0)-U(s2); a=abs(F); d=abs(dU(s0))
print("iv: |F(s0)| in",a); print("iv: |u'(s0)| in",d)
u=lambda s:(1-exp(-s))/s
s1=findroot(lambda s:u(s)-u(mpc('0.05','9.4')),mpc('1.34156029','4.74908315'))
print("s1 ~",s1," lambda ~",u(s1)," |s1-s0| =",abs(s1-mpc('1.34156029','4.74908315')))
