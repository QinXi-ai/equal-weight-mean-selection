"""Exact checks for the tangent decomposition, count caps and uniform sampling.

The formulae proved in Sections 48 and 49 apply to real data. These checks
exercise the implementation on rational instances including all group sizes
which occur at the certificate dimensions. They need no numerical libraries.
"""
from fractions import Fraction as F
from math import ceil,floor
from collections import Counter
import sys
from finite_bridge_single_guard import fraction,lift,count,intervals,upper,scores
from finite_bridge_single import read,integer


def law(s,p):
    assert s>=1 and 0<p<=1
    mean=s*p
    q=1+(s-1)*p
    u=floor(q)
    a=mean*(u+1-q)/u
    b=mean*(q-u)/(u+1)
    dist={0:1-a-b,u:a}
    if b:dist[u+1]=b
    assert sum(dist.values())==1 and min(dist.values())>=0
    assert max(dist)==ceil(q)<=s
    assert sum(i*x for i,x in dist.items())==mean
    assert sum(i*(i-1)*x for i,x in dist.items())==s*(s-1)*p**2
    return dist


def check_tangent(t,z,stats):
    L=lift(t,z)
    def curve(x):return x*x/(1-2*x)
    for i in range(17):
        y=t+(z-t)*F(i,16)
        u=fraction(t,z,y)
        v=(y-L*z*u)/t
        c=(y-t)**2/(t*t*(1-2*y))
        assert min(u,v,c)>=0 and u+v+c==1
        assert v*t+u*L*z==y and v*curve(t)+u*L*curve(z)==curve(y)
        stats['tangent']+=1


def check_scores(d,t,z,stats,refined=False,second=None):
    unit=1<<40
    vals=iter(scores(d,t,z,refined,second))
    endpoint=z if second is None else second
    for J in (1,2,3,4,5,6,8):
        data,slack=intervals(t,endpoint,J)
        assert sum(2-p for l,p in data if p<1)==slack
        if refined:slack-=sum(F(1,p.denominator) for l,p in data if p<1)
        assert data[-1][1]>=fraction(t,endpoint,endpoint)
        for j,(l,p) in enumerate(data):
            assert p==F(j+1,J) and t<=l<=endpoint
            assert fraction(t,endpoint,l)<=F(j,J)
            stats['intervals']+=1
        if second is not None:data=(*data,(second,F(1)))
        for i in range(32):
            a=t*F(i,32)
            A,B,C=next(vals)
            assert A>=0 and B<=0 and C>=0
            rate=max(p*(1-2*l)/(l-a)**2 for l,p in data)
            raw=rate*(1-2*a)**2,-2*rate*a*(1-a),d*rate*a*a+slack
            assert all(F(y-1,unit)<x<=F(y,unit) for x,y in zip(raw,(A,B,C)))
            stats['coefficients']+=3
    assert next(vals,None) is None
    for i in (0,1,2,5,10):
        ys=[t+F(j,10)*(z-t) for j in range(1,i+1)]
        lo=sum(ys,F(0))
        Z=sum((y*y/(1-2*y) for y in ys),F(0))
        bound=sum(fraction(t,endpoint,y) if y<=endpoint else F(1) for y in ys)
        assert count(d,t,z,lo,Z,refined,second)>=ceil(bound)
        if second is not None and ys:
            x=max(ys)
            residual=Z-x*x/(1-2*x)
            assert 1+count(d-1,t,z,lo-x,residual,refined,second)>=ceil(bound)
            stats['largest removed']+=1
        stats['water']+=1


def check_pair(t,u,z,stats):
    from finite_bridge_pair import scales
    A,B=scales(t,u,z)
    for i in range(25):
        y=u+(z-u)*F(i,24)
        a=y*(z-y)*(1-2*u)/(A*u*(z-u)*(1-2*y))
        b=y*(y-u)*(1-2*z)/(B*z*(z-u)*(1-2*y))
        assert min(a,b,1-a-b)>=0
        assert a*A*u+b*B*z==y
        assert a*A*u*u/(1-2*u)+b*B*z*z/(1-2*z)==y*y/(1-2*y)
        stats['second triangle']+=1


def check_uniform(d,M,stats):
    # The extremal upper endpoint is ceil(E[X^2]/E[X]) unless
    # a positive lower endpoint is forced. For the latter, apply
    # the same argument to X minus its forced lower endpoint.
    for N in range(d+1):
        low=max(0,N+M-d)
        mean=F(N*M,d)
        second=mean+F(N*(N-1)*M*(M-1),d*(d-1))
        end=low if mean==low else ceil((second-low*mean)/(mean-low))
        assert upper(d,M,N)==end
        assert low<=end<=min(M,N)
        stats['uniform']+=1


def main(batches):
    stats=Counter()
    seen=set()
    for batch in batches:
        for rec,joint,proof,boxes in read(batch):
            d,n,_,_,_,t,_=rec
            refined=batch.startswith(('slide','pair'))
            second=None
            if refined:
                t0=t
                if batch.startswith('pair'):
                    t,second,z,M,extension,blocks=proof
                    proof=z,M,blocks
                    check_pair(t,second,z,stats)
                else:t,extension,proof=proof
                if len(extension)==3:
                    u,M2,inner_blocks=extension
                    check_tangent(t0,u,stats)
                    p=fraction(t0,u,t)
                    assert max(law(integer(M2),p))<=len(inner_blocks)
                    stats['nested group laws']+=1
            z,M,blocks=proof
            check_tangent(t,z if second is None else second,stats)
            check_scores(d,t,z,stats,refined,second)
            check_uniform(d,integer(M),stats)
            seen.add(d)
            stats['cells']+=1
    for s in range(1,max(seen)+1):
        for J in (1,2,3,4,5,6,8):
            for j in range(1,J+1):
                p=F(j,J)
                dist=law(s,p)
                assert max(dist)<=s*p+(2-p-F(1,p.denominator) if p<1 else 0)
                stats['group laws']+=1
    print('PASS tangent and counting',dict(stats))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    main(sys.argv[1:])
