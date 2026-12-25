"""Independent algebra checks for the clipped water energy certificate."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import sys

from finite_bridge_single import read, parameters
from finite_bridge_water_clipped import Guard, coefficients
from universal_geom_spread import root_advance


def check(g,u,t,s,stats):
    params=coefficients(g,u,t,s)
    if not params:return
    K,v,slope,bias=params
    assert v==g.g(t) and bias+slope*t==t*v
    assert K>=g.e-g.g(u)
    def gap(y,w):
        return K*(bias+slope*y-y*w)-y*(w-v)**2
    # Both sides are cubic polynomials after multiplying by (1-2*y)^2.
    for j in range(4):
        y=u*j/3
        lhs=gap(y,g.g(y))*(1-2*y)**2
        rhs=g.k*(y-t)**2*(K*(1-2*y)-g.k*y)/(1-2*t)**2
        assert lhs==rhs and lhs>=0
        stats['cubic values']+=1
    tau=(g.e+s)/(g.k+2*(g.e+s))
    if tau<u:
        assert g.g(tau)==-s
        # The clipped endpoint is affine on [tau,u]. For each fixed y
        # the gap is concave in the clipped value.
        for y in (tau,u):
            assert gap(y,-s)>=0
        for j,q in product(range(1,4),repeat=2):
            y=(j*u+(4-j)*tau)/4
            w=(q*g.g(y)-(4-q)*s)/4
            assert gap(y,w)>=0
        stats['clipped intervals']+=1
    a,c=F(g.n,6),F(g.n,6)+F(1,100)
    for H,J,P in g.terms:
        rows=[]
        for A in (a,c):
            row=(A+H,(2*v-K)*A+J,P+(K*slope-v*v)*(g.n-A)+g.d*K*bias)
            rows.append(row)
            for w in (F(0),F(1,8),F(1,2)):
                y=g.n-A
                energy=A*w*w+2*v*A*w-v*v*y+K*(bias*g.d+slope*y-A*w)
                assert energy+H*w*w+J*w+P==row[0]*w*w+row[1]*w+row[2]
                stats['quadratic values']+=1
        updated=root_advance(s,rows)
        if updated>s:
            for A,B,C in rows:
                assert A>0 and all(A*w*w+B*w+C<=0 for w in (s,updated))
            stats['root updates']+=1


def main(batches):
    stats=Counter()
    for idx in batches:
        assert idx.startswith(('pairw','pairv','pairb'))
        for rec,joint,proof,boxes in read(idx):
            d,n=rec[:2]
            g=Guard(d,n,parameters(*rec[:5])[0],replay={})
            t,u,z=proof[:3]
            high=(g.e+g.coarse)/(g.k+2*(g.e+g.coarse))
            for endpoint in (u,z,high,(high+F(1,2))/2,high+F(1,10000)):
                for frac in (F(0),F(1,3),F(3,4),F(7,8),F(1)):
                    for v in (g.coarse,g.coarse+F(1,100),g.coarse+F(1,10)):
                        check(g,endpoint,t*frac,v,stats)
            stats['cells']+=1
    assert stats['cells'] and stats['clipped intervals']
    print('PASS clipped water algebra',dict(stats))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    main(sys.argv[1:])
