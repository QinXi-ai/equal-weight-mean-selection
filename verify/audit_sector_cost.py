"""Rational tests of the sector bounds, independent of the outer-box proof.

Exercise the mixture reconstructed by audit_range_cost on a fresh set of
budgets. Check the translated grid, signed charge and the linear-clique
energy estimate separately including inputs with nonconstant weights.
"""
from fractions import Fraction as F
from itertools import product
from random import Random
from collections import Counter
from functools import lru_cache

import guard_sector_cost as guard
from audit_range_cost import above, audit_one, onset, squared_branch, envelope_upper


@lru_cache(None)
def caps(R,end,x,z):
    return guard.water.verify(R,end,x,z,F('.03'))


def configure(R,end,d,n,cut,*,guard=guard,drop=F(1,4)):
    stop=guard.spec(R)['z']
    for l,r in zip(map(F,('0','.24','.425','.57','.64')),
                   map(F,('.24','.425','.57','.64',stop))):
        if (l*n)**3<=d*d<=(r*n)**3:
            guard.parameters(R,end,caps(R,end,l,r),cut,drop)
            return r
    raise ValueError((R,end,d,n))


def samples(R=18,end=20,on=472,seed=247,cut=F('.136'),*,guard=guard,drop=F(1,4)):
    onset(R**3,on,seed)
    stats=Counter()
    used=Counter()
    for s in range(R,2*end+1):
        d,n=(s**3+3*s*s-2)//2,s*s
        if not R**3<=d<=end**3:continue
        used[configure(R,end,d,n,cut,guard=guard,drop=drop)]+=1
        b=F(d+1-n,d)
        p=(n+s)//2
        y,z,w=squared_branch(d,n,p)
        assert y-w*b>0 and (y-w*b)**2==z
        above(d,n,b)
        for vals in ((),(F(1,2),),(F(3,2),F(1,3)),(F(1,2),F(2),F(1,4))):
            for j in (0,1,2):
                audit_one(R,end,d,n,b,F(1,s+1),vals,F(j,s),stats,guard=guard)
        print('PASS sector switch',d,n,dict(stats),flush=True)
    d=R**3
    for n in (on,round(R*R/F('.60')),2*R*R,3*R*R,5*R*R):
        used[configure(R,end,d,n,cut,guard=guard,drop=drop)]+=1
        b,p=envelope_upper(d,n)
        p0=seed if n==on else p
        for j in (-2,-1,1,2):
            t0=F(p0,d*b+p0)+F(j,5*d)
            for vals in ((),(F(11,10),),(F(9,10),),(F(7,5),F(2,3))):
                audit_one(R,end,d,n,b,t0,vals,F(1,10**7),stats,guard=guard)
        print('PASS sector envelope',d,n,p,dict(stats),flush=True)
    assert len(used)==5 and stats['small']>0
    print('PASS sector mixture totals',dict(stats),used,flush=True)


def local():
    rng=Random(122409)
    grids=weights=costs=matrices=0
    for _ in range(64):
        # A translated grid has six bins, two of them clipped.
        g=F(rng.randrange(71,101),1000)
        sig=F(rng.randrange(1,61),1000)
        endpoints=[-sig+(g+sig)*j/5 for j in range(6)]
        width=(g+sig)/5
        for j in range(17):
            lam=F(j,16)
            pts=[-sig]+[t+width*lam for t in endpoints[:5]]+[g]
            assert pts==sorted(pts)
            for kind in range(3):
                def expr(xs):
                    if kind==0:return xs[:-1]
                    if kind==1:return xs[1:]
                    return [max(abs(a),abs(b)) for a,b in zip(xs,xs[1:])]
                a,b=expr([-sig]+endpoints),expr(endpoints+[g])
                c=expr(pts)
                for x,y,z in zip(a,b,c):
                    assert abs(z)<=abs(x)*(1-lam)+abs(y)*lam
                    weights+=1
            grids+=1
    for jj in range(64):
        u=F(rng.randrange(78,101),100)
        a=F(rng.randrange(30,85),100)
        lower=F(rng.randrange(20,50),100)
        q=F(rng.randrange(0,10),1000)
        s=F(rng.randrange(-8,9),100)
        v=abs(q-s)
        ell=max(0,(lower-abs(s))/u)
        for j in range(-200,201):
            Y=u*j/200
            if a*u+Y<=0 or abs(Y+s)<lower:continue
            cost=(Y+q)**2*(u-Y)/(a*u+Y)
            for k,kmax in ((max(0,ell-q/u)**2/((a+ell)*(1+ell)),)*2,
                (max(0,lower-v)**2/((a*u+lower)*(u+lower)),lower**2/((a*u+lower)*(u+lower)))):
                need=(u*u-Y*Y)*k
                if Y<0 and ell<a:
                    out=max(0,ell-q/u)**2*(1+ell)/(a-ell)
                    need+=u*u*max(0,out-kmax*max(0,1-ell*ell))
                assert cost>=need
                costs+=1
    for i in range(160):
        # Check directly with inner products in the original variables.
        size=rng.randrange(3,15)
        v=[F(rng.randrange(-90,91),100) for _ in range(size)]
        w=[F(rng.randrange(-90,91),100) for _ in range(size)]
        d=[F(rng.randrange(1,100),100) for _ in v]
        def dot(x,y):return sum(aa*bb*dd for aa,bb,dd in zip(x,y,d))
        b=F(rng.randrange(1,30),10)
        a=F(1,1+int(dot(v,v)))
        E=a*dot(v,v)
        bp=b/(1+b*dot(w,w))
        k=dot(v,w)*bp
        Z=[x-k*y for x,y in zip(v,w)]
        delta=1-E+a*bp*dot(v,w)**2
        assert E<1 and delta>0
        assert a*dot(Z,Z)/delta<=E/(1-E)
        for x,y,s in zip(v,w,Z):
            assert a*s*s/delta<=a*x*x/(1-E)+bp*y*y
        matrices+=1
    print('PASS sector inequalities',grids,'grids',weights,'endpoints',costs,'signed charges',
          matrices,'rank updates',flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    local()
    samples()
