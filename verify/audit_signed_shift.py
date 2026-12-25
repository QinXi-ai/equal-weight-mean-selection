"""Rational, independent local checks for the signed-shift argument.

The box proof is guard_signed_shift.py.  The checks here exercise the
analytic estimates on explicit signed measures and rebuild full count laws.
"""
from collections import Counter
from fractions import Fraction as F
from random import Random
from itertools import product

from audit_sector_cost import samples
import guard_signed_shift as guard


def shifts():
    rng=Random(122415)
    stats=Counter()
    # A signed cloud with a common residual target. All weights are t_i/U.
    for it in range(1500):
        U=F(rng.randint(78,92),100)
        a=F(rng.randint(35,65),100)
        c=F(rng.randint(3,26),100)
        v=F(rng.randint(0,12),1000)
        q=U*v
        P=F(rng.randint(77,200))
        m=rng.randint(1,8)
        w=[F(rng.randint(1,34),10) for j in range(m)]
        Y=[U*F(rng.randint(1-int(100*a),100),100) for j in range(m)]
        mass=sum(w)
        s=U*sum(h*y for h,y in zip(w,Y))/P
        if c<=abs(s) or any(abs(y+s)<c for y in Y):continue
        neg=sum(h for h,y in zip(w,Y) if y<0)
        energy=sum(h*y*y for h,y in zip(w,Y))+P*s*s/U
        loss=sum(h*(y+q)**2*(U-y)/(a*U+y) for h,y in zip(w,Y))
        ei=(energy-P*s*s/U)/U**2
        lhs=(1-v)*s*P/U**2+v*mass-ei
        assert (2*U*lhs)**2<=mass*loss*(1+a)**2
        assert ei>=energy*P/((P+U*mass)*U**2)
        hp,hn=c-s,c+s
        ncost=max(0,hn-q)**2*(1+hn/U)/(a-hn/U) if hn<a*U else 0
        if hn>=a*U:assert neg==0
        pp=(hp+q)**2/((a+hp/U)*(1+hp/U))
        extra=ncost-pp*max(0,1-(hn/U)**2)
        assert loss>=pp*(mass-energy/U**2)+extra*neg
        if s<=0:
            sr=-s*P/U
            assert neg>=max((hp*mass+sr)/(hp+a*U),
                            (hp*mass+sr)**2/(energy+2*hp*sr+hp**2*mass))
        stats['positive shift' if s>0 else 'nonpositive shift']+=1
        stats['extra positive' if extra>0 else 'extra nonpositive']+=1
        if neg and neg<mass:stats['both']+=1
    assert len(stats)==5 and min(stats.values())>1
    print('PASS signed costs',dict(stats),flush=True)


def weights():
    pairs=tilts=0
    for b,g,sig,beta in [(F(89,100),F(11,100),F(6,100),F(3,1000)),
                         (F(9,10),F(1,10),F(7,100),F(1,1000))]:
        for i in range(1,11):
            op=g*i/10
            ub=max((beta+g*op)/(b*(1-op)),beta+sig**2,sig*g/b,beta/b)
            for j,k in product(range(17),repeat=2):
                u=-sig+(op+sig)*j/16
                v=-sig+(g+sig)*k/16
                assert abs(beta+u*v)<=ub*(1-u)*(1-v)
                e=(u-v)**2 if beta+u*v>=0 else (u+v)**2
                assert e<=u*u+v*v+2*beta
                pairs+=1
    for i,j,h in product((72,80,90,95),range(0,61,5),(0,1,3,5)):
        p0=F(i,100)
        eps=F(j,100)
        d=F(h,100)
        L=guard.TILT
        K1=(1-L*eps/p0)/(p0-eps-d)
        K2=max((1-L*eps/p0)**2/(p0-eps-d),1/(p0-d),
               (1+eps/(2*p0))**2/(p0+eps-d))
        for dr in (0,F(1,10),F(4,10)):
            p=p0+dr
            for l in range(-10,11):
                u=eps*l/10
                amp=1+(L if u<=0 else F(1,2))*u/p
                assert amp/(p+u-d)<=K1 and amp**2/(p+u-d)<=K2
                tilts+=1
    print('PASS activation pairs',pairs,'conditional tilt bounds',tilts,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    shifts()
    weights()
    samples(15,18,323,170,F('.14'),guard=guard,drop=F('.29'))
