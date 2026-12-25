"""Precompute each possible marked and unmarked entry in a binary row.

Each iteration preserves the ordering of projected_laws.patterns exactly.
Used only in discovery. The public check command recomputes the individual
entries by fraction arithmetic.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement
from math import lcm,gcd
from sparse_replay import fields
import projected_laws as pl
import fast_low


class Prepared:
    def __init__(self,d,n,b,row):
        self.d,self.n,self.b=d,n,b
        self.row=row
        _,H,r,points,mark=row
        assert H==1
        marks=pl.marked_points(mark)
        self.symbols=u=points+marks
        self.p=p=len(points)
        self.fixed=tuple(range(p,len(u)))
        self.m=r
        L=d-len(marks)
        assert 2<=r<=L
        a=F(L,r)
        c=F(L*(L-1),r*(r-1))
        alpha=1+b/n
        kap=2*b-alpha
        A=[(a if i<p else 1)*(alpha*x+kap*y)/2 for i,(x,y) in enumerate(u)]
        B=[[(c if i<p and j<p else a if min(i,j)<p else 1)*kap*(x*t+y*s)/2
             for j,(s,t) in enumerate(u)] for i,(x,y) in enumerate(u)]
        self.q=q=lcm(*(v.denominator for v in A),*(v.denominator for r0 in B for v in r0))
        self.A=[v.numerator*(q//v.denominator) for v in A]
        self.B=[[v.numerator*(q//v.denominator) for v in v0] for v0 in B]

    def records(self,control=False):
        q,A,B=self.q,self.A,self.B
        pp,mm=self.p,self.m
        marks=self.fixed
        final=(1,)*len(marks)
        for ix,pattern in enumerate(combinations_with_replacement(range(pp),mm)):
            freq=[0]*pp
            for i in pattern:freq[i]+=1
            idx=tuple(sorted((i for i in range(pp) if freq[i]),key=lambda i:-freq[i]))
            c=tuple(freq[i] for i in idx)+final
            idx+=marks
            rhs=[q]
            rhs.extend(A[i]*k for k,i in zip(c,idx))
            rhs.extend(B[idx[i]][idx[j]]*c[i]*(c[j]-(i==j)) for i,j in fields(c,())[0])
            g=gcd(*rhs)
            if g>1:rhs=[v//g for v in rhs]
            if control or ix<2 or ix%1009==0:
                points=tuple(self.symbols[j] for j in pattern)
                c0,y0=pl.one(self.n,self.b,1,self.d,points,self.row[-1])
                assert c==c0 and rhs==pl.exact(y0)
            yield c,rhs

    def generate(self,prefix,key):
        import os
        if os.environ.get('PROJECTED_BASIS'):
            from projected_native import solve as solve_one
        else:
            solve_one=lambda n,c,y:fast_low.model(n,c).solve(y)
        for i,(c,y) in enumerate(self.records()):
            line=next(prefix,None)
            if not line:
                line=solve_one(self.n,c,y)
                if not line:raise ArithmeticError((key,i,c))
            yield line

    def replay(self,f):
        stats=0
        hits=0
        for c,y in self.records():
            hits+=fast_low.check(c,self.n,y,f.readline())
            stats+=1
        assert stats and not f.read()
        return stats,hits


def audit(nmax=90):
    from projected_plan import TABLE
    from itertools import islice
    import random
    sample=random.Random(1313)
    tests=0
    groups=0
    for (d,n),spec in TABLE.items():
        b,rows=pl.plan(d,n,spec)
        choices=[row for row in rows if row[1]==1]
        if not choices:continue
        for row in sample.sample(choices,k=1):
            prep=Prepared(d,n,b,row)
            groups+=1
            for (k,rhs),(p,mark) in zip(islice(prep.records(True),nmax),
                                        islice(pl.patterns(row),nmax),strict=True):
                c,y=pl.one(n,b,1,d,p,mark)
                assert k==c and rhs==pl.exact(y)
                tests+=1
    print('PASS binary ordering and every entry',groups,tests,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    audit()
