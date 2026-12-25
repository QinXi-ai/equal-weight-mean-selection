"""Exact polynomial and KKT regressions, with Python standard library only."""
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement,product
from math import comb


class Poly(dict):
    """Sparse polynomials in commuting symbols over the integers."""
    def __init__(self,v):
        if isinstance(v,int):v={():v}
        if isinstance(v,str):v={(v,):1}
        super().__init__({m:c for m,c in v.items() if c})
    def __add__(self,other):
        terms=dict(self)
        for m,c in Poly(other).items():terms[m]=terms.get(m,0)+c
        return Poly(terms)
    __radd__=__add__
    def __neg__(self):return Poly({m:-c for m,c in self.items()})
    def __sub__(self,other):return self+(-other)
    def __rsub__(self,other):return other+(-self)
    def __mul__(self,other):
        terms={}
        for a,c in self.items():
            for b,e in Poly(other).items():
                m=tuple(sorted(a+b))
                terms[m]=terms.get(m,0)+c*e
        return Poly(terms)
    __rmul__=__mul__
    def __pow__(self,n):
        assert type(n) is int and n>=0
        result=Poly(1)
        for _ in range(n):result=result*self
        return result
    def derivative(self,x):
        return Poly({m[:m.index(x)]+m[m.index(x)+1:]:c*m.count(x)
                     for m,c in self.items() if x in m})


def identities():
    d,n,p,b,q=map(Poly,'dnpbq')
    D=d-2*p+1
    x=d*b
    j=p-1
    h=x+p
    H=2*d*p-(2*p-1)*h
    A=n*j*d**2
    B=d*p*(2*n*(d-p)-D)
    C=n*p*(d-p)*(d-p+1)
    P=A*b**2-B*b+C
    # P = -n d p D F(b).  Clear each denominator before expanding.
    assert P==n*j*(x-p)**2-d*p*D*((2*n-1)*b-n)
    assert B**2-4*A*C==d**2*p*D*(4*n*(d-p)*(n-p)+p*D)
    assert p*D*((2*n-1)*(d+1-p)-d*n)-n*j*D**2==(d+1-p)*D*(n-p)
    assert P.derivative('b')==2*n*j*d*(x-p)-d*p*D*(2*n-1)
    assert ((x-p)**2).derivative('d')*d*D-(x-p)**2*(d*D).derivative('d')==(x-p)*H
    assert 2*d*p-(2*p-1)*(d+1)==D
    # v=p(d-n)/(dn).  The left side is -d n^2 D F(v).
    assert d*n**2*D-p*(d-n)*(2*n-1)*D+j*p*(d-2*n)**2==(
        (d**2+d-2*p)*(n-p)**2+p*(3*d-2*p-1)*(n-p)+p*(d-p))
    err=n*(q*(x-p)*h*H+d*p**2*H+(x-p)*(q*h-d*p)**2)
    var=d*p*H*(n*h-p)+d*p*(x-p)*(n*h-d*p)
    assert err-b*var==p*h*P+n*(x-p)*h**2*(q-p)*(q-p+1)
    print('PASS 8 integer polynomial identities including the full q-dependent witness')


def check_law(d,n,t,rho,b,atoms):
    # Anchor at zero.  G=I+rho 11^T is the Gram matrix of the other points.
    x=[n-d*t]+[t]*d
    assert min(x)>0 and sum(x)==n and 0<b<1 and rho>=0
    assert sum(atoms.values())==1 and min(atoms.values())>0
    ids=range(d+1)
    def coordinate(L):return list(L[1:])
    def inner(u,v):
        return sum(c*h for c,h in zip(u,v,strict=True))+rho*sum(u)*sum(v)
    def gram(v):return [c+rho*sum(v) for c in v]
    Q=[[int(i==j)*x[i]-x[i]*x[j]/n for j in ids] for i in ids]
    variance=sum((int(i==j)+rho)*Q[i][j] for i,j in product(range(1,d+1),repeat=2))
    assert variance>0
    allowed=set()
    for labels in combinations_with_replacement(ids,n):
        K=tuple(labels.count(i) for i in ids)
        err=coordinate([K[i]-x[i] for i in ids])
        val=inner(err,err)
        assert val>=b*variance
        if val==b*variance:allowed.add(K)
    assert set(atoms)<=allowed
    mu=[sum(w*K[i] for K,w in atoms.items()) for i in ids]
    for i,j in product(ids,repeat=2):
        v=sum(w*(K[i]-x[i])*(K[j]-x[j]) for K,w in atoms.items())
        assert v==b*Q[i][j]
    left=gram(coordinate([mu[i]-x[i] for i in ids]))
    assert left==[b/n*c-b*(1+rho)/2 for c in gram(coordinate(x))]
    center=(1+rho)/(2*(1+d*rho))
    z=[[int(i==j)-center for j in range(1,d+1)] for i in ids]
    assert len(set(inner(v,v) for v in z))==1
    def diff(K):return [K[i]-t for i in range(1,d+1)]
    for i in ids:
        assert mu[i]>=b*x[i]
        for c in range(d):
            assert sum(w*K[i]*diff(K)[c] for K,w in atoms.items())==b*x[i]*z[i][c]
    tests=0
    for i,j in combinations(ids,2):
        for a,c in ((1,0),(0,1),(1,1),(1/x[i],1/x[j]),(F(2,3),F(5,4))):
            assert sum(w*abs(a*K[i]-c*K[j]) for K,w in atoms.items())>=b*(a*x[i]+c*x[j])
            tests+=1
        assert 4*b*x[i]*x[j]<=x[i]+x[j]
    return len(allowed),len(atoms),tests


def probes():
    rows=[]
    for n in range(2,18):
        b=F(n,2*n-1)
        rows.append(check_law(1,n,F(1,2),F(0),b,{(n,0):1-b/2,(n-1,1):b/2}))
    for d,n in [(4,2),(6,3),(7,3),(8,4),(9,4)]:
        atoms={tuple(int(i in S) for i in range(d+1)):F(1,comb(d+1,n))
               for S in combinations(range(d+1),n)}
        rows.append(check_law(d,n,F(n,d+1),F(1),F(d+1-n,d),atoms))
    # At (6,3) p=2 also attains the regular branch.  This asymmetric law uses
    # both 1- and 2-tail layers.  Its expectation differs from the target.
    atoms={}
    for q,weight in ((1,F(4,9)),(2,F(5,9))):
        for S in combinations(range(1,7),q):
            atoms[(3-q,)+tuple(int(i in S) for i in range(1,7))]=weight/comb(6,q)
    rows.append(check_law(6,3,F(1,3),F(1,3),F(2,3),atoms))
    print('PASS joint KKT tests',len(rows),'nearest, active, exchange',*map(sum,zip(*rows)))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    identities()
    probes()
