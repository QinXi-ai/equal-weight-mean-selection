"""Standard-library proof of polynomial signs and score decompositions."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from random import Random


class Poly(dict):
    def __add__(self,q):
        p=defaultdict(int,self)
        if type(q)==int:q={(0,0):q}
        for k,x in q.items():p[k]+=x
        return Poly({k:x for k,x in p.items() if x})

    __radd__=__add__

    def __neg__(self):return self*(-1)
    def __sub__(self,q):return self+(-q)
    def __rsub__(self,q):return q+(-self)

    def __mul__(self,q):
        p=defaultdict(int)
        if type(q)==int:q={(0,0):q}
        for (i,j),x in self.items():
            for (a,b),y in q.items():p[i+a,j+b]+=x*y
        return Poly({k:x for k,x in p.items() if x})

    __rmul__=__mul__

    def __call__(self,x,y):
        return sum(w*(x**i)*(y**j)for (i,j),w in self.items())


def coefficients():
    x=Poly({(1,0):1});y=Poly({(0,1):1})
    A=1+3*x;B=1+3*y
    M=1+2*x+2*y+5*x*y
    U=(1+x)*(1+y)
    R=A*B*U+x*B*B*(1+x)+y*A*A*(1+y)
    bound=((B*B*M+2*B*(x-y))*U-R)
    reserve=((A*M-(x-y))*B*M-(x-y)*(x-y))*U-R*M
    for p in (bound,reserve):
        assert min(p.values())>0
    return bound,reserve


def table(t,s):
    z=F(0)
    P={(0,0):1-t-s+2*t*s,(0,1):s*(1-2*t),(1,0):t*(1-2*s),(1,1):2*t*s}
    X={(0,0):(t-s)/P[0,0],(0,1):1/(1-2*t),(1,0):-1/(1-2*s),(1,1):z}
    assert min(P.values())>=0 and sum(P.values())==1
    assert sum(P[c]*X[c]for c in P)==0
    assert sum(P[c]*c[0]*X[c]for c in P)==-t
    assert sum(P[c]*c[1]*X[c]for c in P)==s
    L2=(1+sum(P[c]*X[c]**2 for c in P))/P[0,0]
    return P,X,L2


def checks():
    bound,reserve=coefficients()
    size=0
    for i in range(21):
        for j in range(21):
            t=F(i,60);s=F(j,60)
            P,X,L2=table(t,s)
            q=X[0,0]
            assert L2-q*q>=1
            assert (1+(1-3*s)*q)**2>=(1-3*s)**2*L2
            assert (1-(1-3*t)*q)**2>=(1-3*t)**2*L2
            assert 1-(1-3*t)*q>=(1-3*t)*(1-3*s)*L2
            if i<20 and j<20:
                x=t/(1-3*t);y=s/(1-3*s)
                A=1+3*x;B=1+3*y;M=1+2*x+2*y+5*x*y;U=(1+x)*(1+y)
                assert M/(A*B)==P[0,0] and q==(x-y)/M
                assert bound(x,y)==((B+q)**2-L2)*M*U
                assert reserve(x,y)==(1-q/A-L2/(A*B))*A*B*M*M*U
                for a,b in [(B,A),(B+13,A),(B,A+6),(B+7,A+4)]:
                    assert (a+q)**2>=L2 and (b-q)**2>=L2
                    assert (1-3*t)*(1-3*s)*(1+a*b)*L2<=L2+(a+q)*(b-q)
            size+=1
    print('PASS rank-one score polynomials and residual bounds',len(bound),len(reserve),size,flush=True)


def partition():
    rng=Random(8243)
    count=0
    for m in range(2,18):
        for rep in range(16):
            ab=[(F(rng.randint(10,34),10),F(rng.randint(3*m,10*m)))for _ in range(m)]
            ab[0]=(F(1),ab[0][1])
            ab=[tuple(reversed(z))if rng.randrange(2)else z for z in ab]
            weights=[1/(1+a*b)for a,b in ab]
            if sum(weights)>F(1,3):continue
            t=s=F(0)
            left=set(range(m));I={};J={}
            while left:
                for k in sorted(left):
                    a,b=ab[k]
                    if a*(1-3*s)<=1:
                        I[k]=1/(1+b)
                        t+=I[k]
                        break
                    if b*(1-3*t)<=1:
                        J[k]=1/(1+a)
                        s+=J[k]
                        break
                else:break
                left.remove(k)
                assert t+s-3*t*s<=sum(weights[i]for i in [*I,*J])
                assert max(t,s)<=F(1,3)
            assert I or J
            P,X,L2=table(t,s)
            q=X[0,0]
            used=F(0)
            for i in left:
                a,b=ab[i]
                assert min(X.values())>=-a and max(X.values())<=b
                assert min(a+q,b-q)**2>=L2
                used+=L2/(L2+(a+q)*(b-q))
            assert used<=F(1,3)
            def split(group,bit,mass):
                if bit:return [(i,v/mass)for i,v in group.items()]
                return [(None,F(1))]
            mu=[F(0)]*m
            moments={h:F(0)for h in combinations(range(m),2)}
            for c,p in P.items():
                if not p:continue
                for i,pi in split(I,c[0],t):
                    for j,pj in split(J,c[1],s):
                        u=[X[c]]*m
                        for k in I:u[k]=1/I[k]-1 if k==i else -1
                        for k in J:u[k]=1-1/J[k] if k==j else 1
                        for k,h in enumerate(u):
                            assert -ab[k][0]<=h<=ab[k][1]
                            mu[k]+=p*pi*pj*h
                        for k,l in moments:
                            diff=L2 if c==(0,0) and k in left and l in left else F(0)
                            moments[k,l]+=p*pi*pj*(u[k]*u[l]-diff)
            assert all(h==0 for h in mu)
            assert all(z==-1 for z in moments.values())
            count+=1
    print('PASS score partition, signal and all conditional products',count,flush=True)


def tests():
    if not __debug__:raise RuntimeError('Run without -O')
    checks()
    partition()


if __name__=='__main__':tests()
