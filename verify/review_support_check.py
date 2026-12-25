"""Exact finite regressions for the projection and simultaneous-readout bounds."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement,product
from math import comb
from random import Random


def dot(u,v):return sum(a*b for a,b in zip(u,v,strict=True))
def sq(u):return dot(u,u)
def diff(u,v):return tuple(a-b for a,b in zip(u,v,strict=True))
def average(points,weights):
    return tuple(dot(row,weights) for row in zip(*points,strict=True))


def eliminate(rows,width):
    rank=0
    for j in range(width):
        k=next((i for i in range(rank,len(rows)) if rows[i][j]),None)
        if k is None:continue
        rows[k],rows[rank]=rows[rank],rows[k]
        v=rows[rank][j]
        rows[rank]=[x/v for x in rows[rank]]
        for i in range(len(rows)):
            if i==rank or not rows[i][j]:continue
            c=rows[i][j]
            rows[i]=[x-c*y for x,y in zip(rows[i],rows[rank],strict=True)]
        rank+=1
    return rank


def vertices(z,r):
    for k in range(1,min(len(z),r+1)+1):
        for S in combinations(range(len(z)),k):
            a=[[F(1)]*(k+1)]+[[z[i][j] for i in S]+[F(0)] for j in range(r)]
            if eliminate(a,k)!=k or any(row[-1] for row in a[k:]):continue
            q=[row[-1] for row in a[:k]]
            if min(q)<=0:continue
            assert sum(q)==1 and not any(average([z[i][:r] for i in S],q))
            yield S,q


def sample(z,n,S):
    for labels in combinations_with_replacement(S,n):
        yield tuple(sum(row)/n for row in zip(*(z[i] for i in labels),strict=True))


def projection(points,weights,r,n,rng,stats):
    assert 1<=r<=3 and (n<=3 or r==1)
    u=F(1,2*n-1)
    w=[F(v,sum(weights)) for v in weights]
    center=average(points,w)
    z=[diff(a,center) for a in points]
    V=dot(w,map(sq,z))
    if not V:return
    tail=dot(w,[sq(v[r:]) for v in z])
    output=list(sample(z,n,range(len(z))))
    best=min(map(sq,output))
    candidates=[]
    for S,q in vertices(z,r):
        x=[z[i][:r] for i in S]
        y=[z[i][r:] for i in S]
        nu=average(y,q)
        vx=dot(q,map(sq,x))
        sy=dot(q,map(sq,y))
        Vstar=vx+(1+1/u)*(sy-sq(nu))
        cap=u*vx+(1+u)*sy
        candidates.append(cap)
        values=[]
        for v in sample(z,n,S):
            scaled=sq(v[:r])+(1+1/u)*sq(diff(v[r:],nu))
            residual=sq(diff(v[r:],[(1+u)*c for c in nu]))/u
            assert scaled+(1+u)*sq(nu)==sq(v)+residual
            values.append((scaled,v))
            stats['Young identities']+=1
        optimum=min(a for a,v in values)
        assert optimum<=u*Vstar
        active=[v for a,v in values if a==optimum]
        assert all(best<=sq(v)<=cap for v in active)
        if Vstar>0 and optimum==u*Vstar:
            rows=[list(diff(v,active[0])) for v in active[1:]]
            assert eliminate(rows,len(z[0]))==len(S)-1
            stats['full contact span']+=1
        if best==cap:assert not sy
        stats['LP vertices']+=1
    assert best<=min(candidates)<=u*V+tail
    assert not tail or best<u*V+tail
    stats['strict examples' if tail else 'flat examples']+=1
    # A=LR has rank at most r.  H=T^T T can be singular.
    d=len(z[0])
    def matrix(rows,cols):
        return [[rng.randint(-2,2) for j in range(cols)] for i in range(rows)]
    for size in (1,2,d):
        T=matrix(size,d)
        L=matrix(d,r)
        R=matrix(r,d)
        def transform(v):return [dot(a,v) for a in T]
        def residual(v):
            w=[dot(a,v) for a in R]
            return diff(v,[dot(a,w) for a in L])
        minimum=min(sq(transform(v)) for v in output)
        bound=dot(w,[u*sq(transform(v))+sq(transform(residual(v))) for v in z])
        assert minimum<=bound
        stats['PSD scalarizations']+=1


def common_matrix():
    # Five vertices of a centered regular simplex, n=2, r=2, u=1/3.
    z=[[F(i==j)-F(1,5) for j in range(5)] for i in range(5)]
    def residual(v):return diff(v,[v[0],v[1]]+[-(v[0]+v[1])/3]*3)
    atoms=[]
    for q,risk in ((0,F(7,15)),(1,F(8,15))):
        for a in combinations(range(2),q):
            for b in combinations(range(2,5),2-q):
                p=risk/(comb(2,q)*comb(3,2-q))
                atoms.append((p,average([z[i] for i in a+b],[F(1,2)]*2)))
    assert sum(p for p,v in atoms)==1
    basis=[[1]*5,[1,-1,0,0,0],[3,3,-2,-2,-2],[0,0,1,-1,0],[0,0,1,1,-2]]
    for i,j in product(range(5),repeat=2):
        a,b=basis[i],basis[j]
        def pair(v):return dot(a,v)*dot(b,v)
        assert (not dot(a,b))==(i!=j)
        error=sum(p*pair(v) for p,v in atoms)
        upper=sum(pair(v)/3+pair(residual(v)) for v in z)/5
        if i!=j:assert error==upper==0
        elif i<=2:assert error==upper
        else:assert 0<error<upper
    print('PASS common matrix law',len(atoms),'atoms, 25 exact bilinear comparisons')


def run():
    rng=Random(20041219)
    stats=Counter()
    for n in (1,2,3,4):
        for r in ([1] if n==4 else [1,2,3]):
            projection([[0]*5,[1,0,0,0,0]],[2*n-1,1],r,n,rng,stats)
            for j in range(9):
                size=3+(j%5)
                points=[[rng.randint(-3,3) for c in range(5)] for i in range(size)]
                weights=[rng.randint(1,8) for _ in points]
                projection(points,weights,r,n,rng,stats)
    assert stats['LP vertices']>=200 and stats['full contact span']>=10
    print('PASS projection and strictness',dict(stats))
    common_matrix()


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    run()
