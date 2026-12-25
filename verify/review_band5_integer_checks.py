"""Check adjacent-root signs, Bernstein lower limits, and the rho comparison."""
from collections import Counter
from random import Random
from anchor_rational import F
from review_band5_integer import g,branch,sector,polynomial,lower,Profile


def verify():
    rng=Random(78814)
    stats=Counter()
    g.quarter=F(1,4)
    g.defect=F(1,40)
    g.b,g.down_top=F('.75'),F('.84')
    for args in (('5','5.125','.8235','.8555'),('5.5','5.625','.8138','.8327'),
                 ('5.75','5.875','.7951','.8230'),('6','6.125','.8018','.8148')):
        R,S,x,z=map(F,args)
        profile=Profile(R,S,x,z,bins=64)
        direct=[(d,n) for d in range(125,344) for n in range(1,101)
                if R**3<=d<=S**3 and x**3<=F(d*d,n**3)<=z**3]
        assert profile.targets==direct
        for d,n in direct:
            b=branch(d,n)
            lo=1-F(n-1,d)
            ok=b==lo
            assert lo<=b
            for p in range(2,min(n,d//2)+1):
                j=p-1
                D=d-2*p+1
                A=p*(2*n*(d-p)-D)
                Q=A*A-4*j*p*(d-p)*(d-p+1)*n*n
                def below(y):
                    v=A-2*j*n*d*y
                    return v>=0 and v*v>=Q
                ok=ok or below(b)
                assert not below(b+F(1,10**8))
                stats['adjacent branches']+=1
            assert ok
            stats['pairs']+=1
            poly=polynomial(d,n,b)
            for _ in range(24):
                chi=F(rng.randrange(18,51),100)
                l,h=chi-F(1,250),chi+F(1,250)
                real=b+F(rng.randrange(0,4),10**6)
                T=n*(1-chi)
                C=chi*T
                def H(s):
                    return T*(1-s-(1-s/n)*T/d)/(1-2*T/d)
                if H(real)<=0:continue
                def evalpoly(c):return sum(v*(1-chi)**i for i,v in enumerate(c))
                assert evalpoly(poly[0])==evalpoly(poly[1])*(b*C-H(b)**2)
                ve=real*C-H(real)**2
                assert lower(poly,l,h)<=ve and profile.minimum(l,h)<=ve
                stats['Bernstein values']+=1
                if ve<g.quarter-g.defect:continue
                diff=H(real)**2*F(rng.randrange(2,40),100)
                V=ve+diff
                B=V-g.quarter+g.defect
                hh=H(real)**2-diff
                U=hh/C
                if U<F('.2'):continue
                dummy=(F(0),F(2),F(0),F(1),l,h,F('.2'),F('.99'),F(0),F(0),F(1),F(1),F(0))
                outer=(l,h,F(0),F(0),F(1),F(1),F(1),F(1),F(1),dummy)
                (out,)=profile.filter([outer],B*F('.99'),B*F('1.01'))
                u,v,Hm,Gm,Gp,sig,vmin,cap=out[-1][6:]
                assert u<=U<=v and Hm*Hm<=hh and Gm*Gm<=hh/T**2<=Gp*Gp
                assert hh<=(sig*n*chi)**2 and vmin<=ve
                assert hh*diff<=2*cap*B*hh+(cap*B)**2
                stats['feedback cells']+=1
    assert stats['pairs']>=32 and stats['feedback cells']>=600
    print('PASS exact integer branches, polynomial and signed-cost cap',dict(stats))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    verify()
