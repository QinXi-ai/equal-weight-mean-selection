"""Independent rational identities for the new affine and spread estimates.

No import of the guard, reconstruction program, or any third-party package.
These are local tests, not an interval coverage certificate.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,product
from math import comb


def exchange(stats):
    for d,n,u,v in product((9,13,22,30),(3,5,8),range(1,9),range(3,13)):
        t=[Q((j*u+v)%19+1,85) for j in range(d)]
        b=Q(17,20)
        kap=2*b-1-b/n
        x=max(t)
        e=Q(v,731)
        s=Q(n-1,d)
        r=kap*x*x-(1-2*x)*e
        base=sum(t)/d
        variance=sum((x0-base)**2 for x0 in t)/d
        loss=sum(kap*(x-x0)**2+2*e*(x-x0) for x0 in t)/d-(1-s)*r
        den=1-s*(1-2*x)-2*base
        gain=2*x*base-base**2-variance-s*x*x
        assert loss==den*e-kap*gain
        assert den>=(1-s)*(1-2*x)>0
        cap=x+Q(1,30)
        raw=x*Q(v,13)
        left=max(base,raw)
        def ev(y):
            return 2*base-(base**2+variance)/y-s*y
        assert min(ev(left),ev(cap))<=ev(x)==gain/x
        assert 1-s*(1-2*cap)-2*base>=den
        stats['spread-exchange']+=1


def sharpen(stats):
    for d,u,v in product((12,18,21),range(1,9),range(1,10)):
        t=[Q(20+(j*u+v)%23,500) for j in range(d)]
        T=sum(t)
        b=Q(43,50)
        n=7
        kap=2*b-1-b/n
        def g(x):
            return 1-b-kap*x/(1-2*x)
        H=sum(x*g(x) for x in t)
        He=T*g(T/d)
        U=H*H/(T*(1-T/n))
        a=H*(1-b-H/T)/U
        y=[H*(H/T-g(x))/U for x in t]
        shift=H*(He-H)/(T*U)
        L=max(y)
        def avg(fn):
            return sum(x*fn(yi) for x,yi in zip(t,y))/T
        assert 0<shift<a and L>0 and avg(lambda x:x)==0
        assert avg(lambda x:1/(a+x))==1/(a-shift)
        assert avg(lambda x:(x+shift)**2/(a+x))==shift
        q=(a+L)*shift/(L+shift)
        var=avg(lambda x:x*x)
        term=avg(lambda x:(L-x)*(x+q)**2/(a+x))
        assert term==(a+L)*L*shift/(L+shift)-var>=0
        assert He-H==kap*sum((x-T/d)**2/(1-2*x) for x in t)/(1-2*T/d)**2
        stats['reciprocal-cost']+=1


def latent(stats):
    root_beta=Q(2,25)
    beta=root_beta**2
    hi=Q(3,20)
    norm=Q(17,100)
    assert beta+hi**2==norm**2
    R=Q(1,4)
    # A nonconstant seven-point profile, two rank-one directions.
    for lo in (Q(-1,50),Q(0),Q(1,50)):
        g=[lo+(hi-lo)*i/6 for i in range(7)]
        p=[Q(1+i,120) for i in range(7)]
        c=[Q(1,2)+Q(i,12) for i in range(7)]
        def axis(i,j):
            x=g[i]
            comp=beta+hi*x if j==0 else root_beta*(hi-x)
            return comp/(norm*(1-x)*(Q(4,5) if j==0 else Q(3,5)))
        table=[]
        for j,prob in enumerate((Q(16,25),Q(9,25))):
            a=[axis(i,j) for i in range(7)]
            assert min(a)>=0 and max(a)<=R
            z=[ci*pi*ai for ci,pi,ai in zip(c,p,a)]
            Z=sum(z)
            assert 0<Z<=min(c)*(1-max(p))
            for i in range(7):
                r=[p[k]+(Z*(i==k)-z[k])/c[k] for k in range(7)]
                assert min(r)>=0 and max(r)<=1
                assert sum(ci*(ri-pi) for ci,ri,pi in zip(c,r,p))==0
                table.append((prob*z[i]/Z,r))
        assert sum(pr for pr,_ in table)==1
        for i in range(7):
            assert sum(pr*r[i] for pr,r in table)==p[i]
        for i,j in combinations(range(7),2):
            val=sum(pr*(r[i]-p[i])*(r[j]-p[j]) for pr,r in table)
            assert val==-p[i]*p[j]*(beta+g[i]*g[j])/((1-g[i])*(1-g[j]))
            stats['single-latent-pairs']+=1

    # Nine genuine and one dummy item, with an exact uniform two-subset.
    for h in (Q(17,40),Q(11,25),Q(9,20)):
        for y in (Q(31,100),Q(1,3),Q(7,20)):
            rho=Q(3,10)
            pwt=y*rho
            q=Q(1,5)
            v=Q(2,15)
            R=v/y
            c=[h+(1-h)*i/8 for i in range(9)]
            p=[pwt/ci for ci in c]
            wt=9*pwt
            Z=R*wt
            assert 2*pwt<=rho and R*R*wt+pwt+rho**2/(4*wt)<=rho
            assert rho<=h*(1-max(p))<Z
            assert rho*q*(1-q)/Z==v and v*(10*v-v)==q*(1-q)
            atoms=[]
            for pair in combinations(range(10),2):
                r=[p[i]+rho*((i in pair)-q)/c[i] for i in range(9)]
                assert min(r)>=0 and max(r)<=1
                assert sum(ci*(ri-pi) for ci,ri,pi in zip(c,r,p))==-rho*((9 in pair)-q)
                atoms.append(r)
            for i,j in combinations(range(9),2):
                val=sum((r[i]-p[i])*(r[j]-p[j]) for r in atoms)/comb(10,2)
                assert val==-p[i]*p[j]*R**2
                stats['fixed-size-latent-pairs']+=1


def integer_law(x,v):
    a=x//1
    b=a+1
    w=(x-a)*(b-x)
    assert v>=w
    while (x-a)**2<v:
        a-=1
    while (b-x)**2<v:
        b+=1
    assert (x-a)*(b-x)>=v
    f=(v-w)/((x-a)*(b-x)-w) if (x-a)*(b-x)>w else Q(0)
    law=[]
    for l,r,mass in ((x//1,x//1+1,1-f),(a,b,f)):
        law.extend(((l,mass*(r-x)/(r-l)),(r,mass*(x-l)/(r-l))))
    assert sum(p for _,p in law)==1 and min(p for _,p in law)>=0
    assert sum(k*p for k,p in law)==x and sum((k-x)**2*p for k,p in law)==v
    return law


def slopes(stats):
    tilt,pos,slope=Q(92,100),Q(48,100),Q(7,10)
    T=Q(50)
    P0=Q(45)
    p=Q(4,5)
    t=slope/P0
    for e,j,f,w in product(range(-6,7),range(-9,10),
                           (Q(1,4),Q(3,4),Q(5,4)),(Q(1,4),Q(3,5))):
        P=P0+e
        ax=1+(tilt if e<=0 else pos)*e/P0
        V=f*f+w
        s=Q(j,9)
        c=ax*s+t*f*(1-s*s)
        assert abs(c)<=ax
        def amp(k):
            return ax+t*(k-P)
        table=[]
        for sign in (-1,1):
            mean=P+f*(sign-s)
            nu=V-f*f*(1-s*s)
            for k,pr in integer_law(mean,nu):
                if not pr:
                    continue
                table.append((sign,k,pr*(1+sign*s)/2))
                u=k/T-p
                D=abs(k-P)/T
                bound=1+min(slope*u,tilt*u+(tilt-slope)*D,pos*u+(slope-pos)*D)/p
                assert 0<amp(k)<=bound
        def avg(fn):
            return sum(pr*fn(sign,k) for sign,k,pr in table)
        assert avg(lambda sign,k:k)==P
        assert avg(lambda sign,k:(k-P)**2)==V
        assert avg(lambda sign,k:sign*amp(k))==c
        assert avg(lambda sign,k:sign*(k-P)**2)==s*(V-2*f*f*(1-s*s))
        val=avg(lambda sign,k:sign*amp(k)*(k-P)/f)
        assert val==ax-c*c/ax+(t*f*(1-s*s))**2/ax+t*V*s/f
        stats['affine-moments']+=1


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    stats=Counter()
    for task in (exchange,sharpen,latent,slopes):
        task(stats)
    print('PASS local rational identities',dict(stats))


if __name__=='__main__':
    main()
