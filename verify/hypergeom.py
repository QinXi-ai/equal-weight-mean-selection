"""A fractional-population, exact hypergeometric moment lemma. Standard-library checks."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from verify_tail94 import grouped
import json,gzip
from pathlib import Path
ART=Path(__file__).resolve().parent/'hypergeom_laws.jsonl.gz'

def special(s,t):
    one=F(1)
    v=one+t
    if s==1:return (v,),(v,)
    if s==2:return (v,one),(one,v)
    if s==3:return (v,2*one),(2*one,v)
    if s==4:return (v,2*one,one),(one,v,2*one)
    raise ValueError

def third(h):return h*(h-1)*(h-2)

@lru_cache(None)
def features(m,j,B,finite):
    a=[x for x in grouped((j,)*m,j) if sum(x)>=j-B]
    A=[[1]*len(a)]
    for i in range(m):A.append([x[i]for x in a])
    for i in range(m):
        for k in range(i,m):
            A.append([x[i]*(x[k]-(i==k))for x in a])
    if finite:
        for row in A:row.append(0)
        A.append([third(j-sum(x)) for x in a]+[1])
    return tuple(map(tuple,A))

def vector(s,t,j,B,endpoint):
    l,r=special(s,t)
    m=len(l)
    T=B+s+t
    if B<10:
        W=T*(T-1)
        M=j*(T-1)
        C=F(j*(j-1))
        H=j
    else:
        W=F(1)
        if j==7:
            M=F(1,2)
            C=M*M*(F(6,7) if endpoint==0 else 1)
            H=5
        else:
            M=min(F(1,2),F(j,10+s))
            C=M*M*F(j-1,j)*(F(10+s,9+s) if endpoint else 1)
            H=min(j,5)
    Y=[W]+[M*(x+y)/2 for x,y in zip(l,r)]
    for i in range(m):
        for k in range(i,m):
            Y.append(C*(l[i]*r[k]+r[i]*l[k]-(i==k)*(l[i]+r[i]))/2)
    if B<10:Y.append(C*third(B)/2)
    return features(m,H,B,B<10),Y

def parameter_sets():
    for s in range(1,5):
        for j in range(2,7):
            for B in range(max(0,2*j-s),10):
                yield s,j,B,0
            for e in range(2):yield s,j,10,e
        for e in range(2):yield s,7,10,e

def systems(s,j,B,e,D):
    A,V0=vector(s,F(0),j,B,e)
    _,Vh=vector(s,F(1,2),j,B,e)
    _,V1=vector(s,F(1),j,B,e)
    poly=[(a,4*b-3*a-c,2*(a+c-2*b))for a,b,c in zip(V0,Vh,V1)]
    for i in range(D+1):
        vals=[a+b*F(i,D)+c*F(i*(i-1),D*(D-1)) for a,b,c in poly]
        assert vals[0]>0
        yield A,[z/vals[0]for z in vals]

def replay():
    if not __debug__:raise RuntimeError("Run without -O")
    from certificate import exact_pair
    cnt=0;blocks=0
    with gzip.open(ART,'rt',encoding='ascii')as f:
        for key in parameter_sets():
            D=json.loads(f.readline())
            assert type(D)==int and 2<=D<=256
            blocks+=1
            for A,Y in systems(*key,D):
                exact_pair(A,Y,len(A[0]),f)
                cnt+=1
        assert not f.read()
    print('PASS hypergeometric lemma',blocks,'intervals',cnt,'rational laws',flush=True)

if __name__=='__main__':replay()
