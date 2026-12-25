"""Exact arithmetic checks of the lower-axis columns and shape bounds."""
from fractions import Fraction as F
from random import Random
from collections import Counter
from review_axis_latent import bottom,position_bound,linear


def check():
    stats=Counter()
    rng=Random(1748)
    for _ in range(96):
        beta=F(rng.randrange(7,14),1000)
        bp=beta+F(1,1000)
        eta=F(rng.randrange(13,18),100)
        high=eta+F(1,100)
        b=1-high
        kap=1-2*eta-beta
        klo=1-2*high-bp
        lo=F(rng.randrange(-30,46),1000)
        assert beta+lo*high>0
        g=[lo+(eta-lo)*F(rng.randrange(101),100) for _ in range(rng.randrange(4,19))]
        t=[(eta-x)/(kap+2*(eta-x)) for x in g]
        p=[(1-x)*v for x,v in zip(g,t)]
        T=max(t)+F(1,1000)
        U=F(rng.randrange(40,79),100)
        upU=U+F(1,100)
        z=[(x-lo)/(high-lo) for x in g]
        m=sum(t)/U+F(1,20)
        v=sum(x*y for x,y in zip(z,t))/U
        left=max(F(0),v-F(1,25))
        right=min(m,v+F(1,25))
        cm=max(lo,0)*m+(high-max(lo,0))*right
        e=lo*lo*m+(high**2-lo*lo)*right
        assert cm>=sum(x*y for x,y in zip(g,t))/U
        assert e>=sum(x*x*y for x,y in zip(g,t))/U
        wm=upU*((1-lo)*m-(high-lo)*left)
        um=upU*right*(1-lo-(high-lo)*right/m)
        lm=upU*(1-lo)*(m-left)
        assert sum(p)<=wm
        assert sum(x*y for x,y in zip(p,z))<=um
        assert sum(x*(1-y) for x,y in zip(p,z))<=lm
        if lo>=0:
            a=[x/(1-x) for x in g]
            bcol=[1/(1-x) for x in g]
            ka,kb=F(1),beta
        else:
            a=[(x-lo)/(1-x) for x in g]
            bcol=[(beta+lo*x)/(1-x) for x in g]
            ka,kb=beta/(beta+lo**2),1/(beta+lo**2)
        for i,x in enumerate(g):
            for j,y in enumerate(g):
                assert ka*a[i]*a[j]+kb*bcol[i]*bcol[j]==(beta+x*y)/((1-x)*(1-y))
                stats['column entries']+=1
        for h in map(F,('.25','.4','.55','.7','.9','1')):
            if h*high<lo:continue
            at=(1-h)/(high-lo)
            D=position_bound(lo,T,klo,at)
            tilts=[h+(1-h)*x for x in z]
            cp=[x*y for x,y in zip(tilts,p)]
            assert max(cp)<=D
            A,V,B,W=bottom(lo,high,high,b,bp,upU,m,h,left,right,cm,e)
            for col,k,X,Y in ((a,ka,A,V),(bcol,kb,B,W)):
                assert min(col)>=0 and max(col)**2*k<=X
                assert k*max(col)*sum(q*l for q,l in zip(cp,col))<=Y
                stats['column caps']+=1
            for _ in range(4):
                delta=[rng.randrange(2)-x for x in p]
                dev=abs(sum(x*y for x,y in zip(delta,tilts)))
                bound=linear(lo,high,h,dev,um,lm)
                r,s=F(rng.randrange(-6,7),7),F(rng.randrange(-7,8),3)
                assert abs(sum((r+s*x)*y for x,y in zip(g,delta)))<=bound(r,s)
                stats['linear forms']+=1
    print('PASS lower axis and mean slices',dict(stats))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    check()
