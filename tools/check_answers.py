"""Read the displayed answers back as exact numbers and check their geometry.

Run from the root with python -B tools/check_answers.py [--extended].
Uses only the Python standard library. These finite checks test the software
and the formulas in the text. They do not certify the upper bound.
"""
import argparse
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from random import Random
import re
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import answer


def number_system(q):
    """Check printed radicals in one common field. Rational data use q = 1."""
    class Number:
        def __init__(self,a,b=0):
            self.a,self.b=F(a),F(b)
        def __add__(self,x):
            y=coerce(x)
            return Number(self.a+y.a,self.b+y.b)
        __radd__=__add__
        def __neg__(self):
            return Number(-self.a,-self.b)
        def __sub__(self,x):
            return self+-coerce(x)
        def __rsub__(self,x):
            return -self+x
        def __mul__(self,x):
            y=coerce(x)
            return Number(self.a*y.a+q*self.b*y.b,self.a*y.b+self.b*y.a)
        __rmul__=__mul__
        def __eq__(self,x):
            y=coerce(x)
            return self.a==y.a and self.b==y.b
        def nonnegative(self):
            if self.a>=0 and self.b>=0:return True
            if self.a<=0 and self.b<=0:return False
            return ((self.a*self.a-q*self.b*self.b)*self.a)>=0
    def coerce(x):
        return x if isinstance(x,Number) else Number(x)

    def parse(text):
        match=re.fullmatch(r'\((-?\d+) ([+-]) sqrt\((\d+)\)\)/(\d+)',text)
        if match is None:return Number(F(text))
        a,op,r,c=match.groups()
        r,c=int(r),int(c)
        assert c>0 and isqrt(r)**2!=r
        # sqrt(r) = sqrt(r*q)/q times sqrt(q). This allows the program to
        # simplify different displayed radicals by different square factors.
        common=isqrt(r*q)
        assert common*common==r*q
        return Number(F(int(a),c),F(common if op=='+' else -common,q*c))
    return parse


def check(d,n):
    out=answer.solve(d,n,cross_check=True)
    match=re.search(r'sqrt\((\d+)\)',out['F'])
    parse=number_system(int(match[1]) if match else 1)
    total,excess,b=map(parse,(out['F'],out['C'],out['b']))
    assert total==excess+1 and b==n*excess
    left,right=map(F,out['F_interval'])
    assert (total-left).nonnegative() and (right-total).nonnegative()
    assert 0<=right-left<=F(1,10**12)
    assert (not total.b)==out['attained_by_multiset']
    if not out['classification_applies']:
        assert b*(2*n-1)==n
        assert answer.size_test(out,2*n)['two_point_example_fits']
        return 0,0
    count=irrational=0
    for example in out['populations']:
        p=example['branch']
        a,t,rho=map(parse,(example['anchor_mass'],example['tail_mass'],example['rho']))
        assert a+d*t==1 and a.nonnegative() and a!=0 and t.nonnegative() and t!=0
        assert rho.nonnegative() and rho!=0
        assert 2<=p<=min(n,d//2)
        X=d*b
        D=d-2*p+1
        assert ((2*n-1)*b-n)*p*d*D==n*(p-1)*(X-p)*(X-p)
        assert (d+1-p-X).nonnegative() and (2*X-d).nonnegative()
        assert n*t*(X+p)==p and rho*(2*d*p-(2*p-1)*(X+p))==X-p
        # Compute the minimum cost directly from the Gram matrix, using
        # balanced tail counts, then compare with the count-scale variance.
        u=n*t
        variance=d*u*(1-t)+rho*d*u*a
        assert variance.nonnegative() and variance!=0
        for j in sorted({0,p-1,p,n}):
            v,r=divmod(j,d)
            diagonal=(d-r)*(v-u)*(v-u)+r*(v+1-u)*(v+1-u)
            cost=diagonal+rho*(j-d*u)*(j-d*u)
            gap=cost-b*variance
            assert gap.nonnegative() and (gap==0)==(j in (p-1,p))
        if t.b:
            assert total.b and example['size_multiple'] is None
            assert not answer.size_test(out,10**18)['attainable']
            irrational+=1
        else:
            N=t.a.denominator
            assert not total.b and example['size_multiple']==N
            for size in (N,2*N,N+1):
                hits=[hit for hit in answer.size_test(out,size)['matches'] if hit['branch']==p]
                assert len(hits)==int(size%N==0)
                for hit in hits:
                    assert hit['copies_per_tail']==t*size and hit['anchor_copies']==a*size
        count+=1
    return count,irrational


def grid(extended):
    if not extended:
        return {(d,n) for d in range(1,18) for n in range(1,11)}|{(26,9),(40,14),(61,17),(10**30+7,10**26+1)}
    cases={(d,n) for d in range(1,143) for n in range(1,43)}
    rng=Random(17)
    cases.update((rng.randint(1,10**8),rng.randint(1,10**6)) for _ in range(320))
    for k in range(2,65):
        d,n,_=answer.binary.adjacent_family(k)
        cases.update((d+i,n) for i in (-1,0,1))
        cases.update((answer.binary.onset(k*k)[0]+i,k*k) for i in (-1,0,1))
    return cases|{(10**66+71,10**58+3),(10**256-1,10**221+1)}


if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--extended',action='store_true')
    cases=grid(parser.parse_args().extended)
    count=irrational=0
    for d,n in sorted(cases):
        c,i=check(d,n)
        count+=c
        irrational+=i
    assert len(answer.size_test(answer.solve(9,4),60)['matches'])==2
    assert not answer.size_test(answer.solve(9,4),61)['matches']
    assert len(answer.size_test(answer.solve(40,14),630)['matches'])==2
    print('PASS exact checks of printed answers',len(cases),'pairs,',count,'weighted simplices,',
          irrational,'irrational profiles')
