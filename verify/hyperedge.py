"""Real hypergeometric extension to 2J <= T+2. Exact small moment checks."""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import gzip
from hypergeom import special, grouped, features, third, systems
from certificate import exact_pair
ART=Path(__file__).resolve().parent/'hyperedge_laws.jsonl.gz'

@lru_cache(None)
def large_matrix(m):
    a=[x for x in grouped((5,)*m,5)]
    A=features(m,5,10,False)
    return tuple(row+(0,) for row in A)+(tuple(-third(sum(x))for x in a)+(1,),)

def large_vector(s,e,u,t):
    # u=1/(J-1), T=2/u+e+t. Multiply target by u^2*T*(T-1).
    l,r=special(s,t)
    W=(2+u*(t+e))*(2+u*(t+e-1))
    M=(1+u)*(2+u*(t+e-1))
    C=1+u
    Y=[W]+[M*(x+y)/2 for x,y in zip(l,r)]
    for i in range(len(l)):
        for k in range(i,len(l)):
            Y.append(C*(l[i]*r[k]+r[i]*l[k]-(i==k)*(l[i]+r[i]))/2)
    Y.append(-C*third(s)/2)
    return Y

def bern(v):
    a,b,c=v
    return (a,[2*y-(x+z)/2 for x,y,z in zip(a,b,c)],c)

def large(s,e,first):
    u0=F(1,first-1)
    grid=(F(0),F(1,2),F(1))
    dim=len(special(s,F(0))[0])
    A=large_matrix(dim)
    V=[bern([large_vector(s,e,u*u0,t)for t in grid])for u in grid]
    for vs in zip(*V):
        for Y in bern(vs):
            assert Y[0]>0
            yield A,[y/Y[0]for y in Y]

def cases():
    for s in range(1,5):
        for e in (0,1):
            first=(13+s-e)//2
            assert 2*first-2+e-s>=10 and 2*first-4+e-s<10
            for j in range(2,first):
                B=2*j-2+e-s
                if B>=0:
                    yield ('small',s,e,j,B),systems(s,j,B,0,2)
            yield ('large',s,e,first),large(s,e,first)

def replay():
    if not __debug__:raise RuntimeError("Run without -O")
    cnt=atoms=blocks=0
    with gzip.open(ART,'rt',encoding='ascii')as f:
        for key,it in cases():
            blocks+=1
            for A,Y in it:
                atoms+=exact_pair(A,Y,len(A[0]),f)
                cnt+=1
        assert not f.read()
    print('PASS hypergeometric extension',blocks,'blocks',cnt,'rational laws',atoms,'atoms',flush=True)
if __name__=='__main__':replay()
