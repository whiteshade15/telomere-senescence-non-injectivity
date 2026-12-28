# Monte Carlo of the jump process, uniform shortening on [0,1]; K truncated at KT (only first divisions carry the signal).
import numpy as np, sys
from multiprocessing import Pool
a=0.05; s1=complex(1.3415602917869390,4.7490831484467805); s2=complex(0.05,9.4); eta=a/(2*(abs(s1)+abs(s2))); KT=6
def sample(rng,n,pq):
    if pq is None: return rng.exponential(1/a,n)
    p,q=pq; out=[]; tot=0
    while tot<n:
        x=rng.exponential(1/a,int(1.6*(n-tot))+1000)
        r=1+(eta/a)*np.exp(a*x)*(p*np.exp(-p*x)-q*np.exp(-q*x)).real
        x=x[rng.random(x.size)*1.5<r]; out.append(x); tot+=x.size
    return np.concatenate(out)[:n]
def work(args):
    seed,n,pq=args; rng=np.random.default_rng(seed); x=sample(rng,n,pq); cnt=np.zeros(KT+1,dtype=np.int64)
    for k in range(1,KT):
        x-=rng.random(x.size); dead=x<0; cnt[k]+=dead.sum(); x=x[~dead]
    cnt[KT]=x.size; return cnt
if __name__=="__main__":
    per=int(sys.argv[1]); ch=int(sys.argv[2])
    laws={"f1":(s1,s2),"f2":None,"c1":(s1,complex(0.05,9.0))}
    R={}
    with Pool(4) as p:
        for i,(nm,pq) in enumerate(laws.items()):
            R[nm]=sum(p.imap_unordered(work,[(555000+10000*i+j,per,pq) for j in range(ch)]))
    N=per*ch; print("N per law =",N)
    for nm in R: print(nm,"P(K=k),k=1..5:",np.array2string(R[nm][1:KT]/N,precision=7))
    for nm in ("f1","c1"):
        A=R[nm][1:].astype(float); B=R["f2"][1:].astype(float)
        z=(A-B)/np.sqrt(A+B); print("%s vs f2: z-scores k=1..5,>5: %s ; chi2=%.1f on %d dof ; dP(K=1)=%.2e +- %.1e"%(nm,np.array2string(z,precision=1),(z**2).sum(),KT-1,(A[0]-B[0])/N,np.sqrt(A[0]+B[0])/N))
