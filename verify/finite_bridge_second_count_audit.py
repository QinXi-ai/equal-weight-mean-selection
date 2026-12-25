"""Recompute the nested, two-moment subset sampler in the original label groups."""
from collections import Counter
from fractions import Fraction as F
from math import ceil
import sys
from finite_bridge_second_count import UNIT,intervals,fraction,scores,padding
from finite_bridge_pair import second_cap,integer,scales
from finite_bridge_single import read


def draw(d,m,N):
    lo=max(0,m+N-d)
    mu=F(m*N,d)
    sq=mu+F(m*(m-1)*N*(N-1),d*(d-1))
    if mu==lo:return {lo:F(1)}
    q=(sq-2*lo*mu+lo*lo)/(mu-lo)
    r=int(q)
    x=(mu-lo)*(r+1-q)/r
    y=(mu-lo)*(q-r)/(r+1)
    law={lo:1-x-y,lo+r:x}
    if y:law[lo+r+1]=y
    assert min(law.values())>=0 and sum(law.values())==1
    assert max(law)<=min(m,N)
    assert sum(j*w for j,w in law.items())==mu
    assert sum(j*j*w for j,w in law.items())==sq
    return law


def sample(d,M,K,KB,stats):
    N,NB=padding(d,M,K,KB)
    sizes=NB,N-NB,d-N
    atoms=[]
    for k,p in draw(d,M,N).items():
        for b,q in draw(N,k,NB).items():
            assert b<=KB and k<=K
            atoms.append((p*q,(b,k-b,M-k)))
    assert sum(w for w,_ in atoms)==1
    for i,s in enumerate(sizes):
        assert sum(w*j[i] for w,j in atoms)==F(M*s,d)
        for k,r in enumerate(sizes):
            assert sum(w*j[i]*(j[k]-(i==k)) for w,j in atoms)==F(M*(M-1)*s*(r-(i==k)),d*(d-1))
            stats['pair equations']+=1
    stats['candidate atoms']+=len(atoms)


def check(rec,proof,stats):
    t,u,z,M,_,blocks=proof
    d=rec[0]
    K,KB=len(blocks),second_cap(blocks)
    if K==KB:return
    sample(d,integer(M),K,KB,stats)
    _,B=scales(t,u,z)
    assert B>=1
    for dim in (d,d-1):
        coeffs=iter(scores(dim,u,z))
        for J in (1,2,3,4,5,6,8):
            data=intervals(u,z,J)
            for i,(l,p) in enumerate(data):
                assert u<=l<=z and fraction(u,z,l)<=F(i,J) and p==F(i+1,J)
            for j in range(32):
                a=u*j/32
                slack=sum(2-p-F(1,p.denominator) for _,p in data if p<1)
                rate=max(p*(1-2*l)/(l-a)**2 for l,p in data)
                raw=(rate*(1-2*a)**2,-2*rate*a*(1-a),dim*rate*a*a+slack)
                assert next(coeffs)==tuple(ceil(x*UNIT) for x in raw)
                stats['score rows']+=1
        assert next(coeffs,None) is None
    stats['capped cells']+=1


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    stats=Counter()
    for idx in sys.argv[1:]:
        assert idx.startswith('pairb')
        for rec,joint,proof,boxes in read(idx):check(rec,proof,stats)
    print('PASS secondary count',dict(stats))
