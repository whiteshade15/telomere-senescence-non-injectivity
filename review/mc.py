# Monte Carlo of the jump process: X~f, divisions at rate 1, each shortening = U1+U2 (triangular on [0,2]),
# senescence at the first division where the length becomes < 0. Senescence time = Gamma(K,1).
import numpy as np, math, sys
from multiprocessing import Pool
a=0.1; b=3.2072113031; eta=a/(2*math.hypot(a,b))
def sample_X(rng,n,bb):
    if bb is None: return rng.exponential(1/a,n)
    out=[]; tot=0
    while tot<n:
        x=rng.exponential(1/a,int(1.6*(n-tot))+1000)
        r=1+(eta/a)*(bb*np.cos(bb*x)-a*np.sin(bb*x))      # f/f2, in [0.5,1.5]
        x=x[rng.random(x.size)*1.5<r]; out.append(x); tot+=x.size
    return np.concatenate(out)[:n]
KMAX=60; TB=np.linspace(0,60,121)
def work(args):
    seed,n,bb=args; rng=np.random.default_rng(seed)
    x=sample_X(rng,n,bb); K=np.zeros(n,dtype=np.int32); alive=np.arange(n)
    while alive.size:
        x[alive]-=rng.random(alive.size)+rng.random(alive.size); K[alive]+=1
        alive=alive[x[alive]>=0]
    t=rng.gamma(K,1.0)
    return np.bincount(np.minimum(K,KMAX),minlength=KMAX+1), np.histogram(t,bins=TB)[0], t.sum(), (t>TB[-1]).sum()
if __name__=="__main__":
    per=int(sys.argv[1]); chunks=int(sys.argv[2])
    laws={"f1":b,"f2":None,"f3(b=2.5)":2.5,"f4(b*1.02)":b*1.02}
    R={}
    with Pool(4) as p:
        for i,(nm,bb) in enumerate(laws.items()):
            r=p.map(work,[(1000*i+j+7+int(sys.argv[3]),per,bb) for j in range(chunks)])
            R[nm]=(sum(q[0] for q in r),sum(q[1] for q in r),sum(q[2] for q in r))
    N=per*chunks; print("N per law =",N)
    q=1-0.9055917006  # P(K=1) under f2 from det.py; geometric reference
    geo=np.array([0]+[q*(1-q)**(k-1) for k in range(1,KMAX)]+[(1-q)**(KMAX-1)])*N
    for nm,(ck,ct,st) in R.items():
        print("%-11s mean T=%.5f  P(K=1)=%.6f P(K=2)=%.6f P(K=3)=%.6f  chi2 vs geometric(K) = %.1f on %d dof"%(nm,st/N,ck[1]/N,ck[2]/N,ck[3]/N,((ck[1:]-geo[1:])**2/geo[1:]).sum(),KMAX-1))
    ref=R["f2"]
    for nm in R:
        if nm=="f2":continue
        ck,ct,_=R[nm]
        c2k=((ck[1:]-ref[0][1:])**2/(ck[1:]+ref[0][1:])).sum()
        c2t=((ct-ref[1])**2/(ct+ref[1])).sum()
        ks=np.abs(np.cumsum(ct)-np.cumsum(ref[1])).max()/N
        print("%-11s vs f2: two-sample chi2 on K = %.1f (%d dof); chi2 on T histogram = %.1f (%d dof); sup|CDF_T diff| on grid = %.2e (noise scale ~%.1e); max z on K=1..5: %.1f"%(nm,c2k,KMAX-1,c2t,len(ct)-1,ks,math.sqrt(2/N)*0.5,np.abs((ck[1:6]-ref[0][1:6])/np.sqrt(ck[1:6]+ref[0][1:6])).max()))
