"""Uniform guards for initial fixed labels with negative auxiliary coefficient.
All proof tests are outward integer intervals. No sampled grid is used.
"""
from collections import Counter
from fractions import Fraction as F
from outward import I,UNIT


def cap_interval(lo,hi):
    if lo>hi:raise ValueError('empty interval')
    return I.raw(lo,hi)


def check(e,x,z,delta,trace=None,ratio=None):
    """x=1/sqrt(h), z=h/k0, delta=L-J. See SIGNED_CORE_ZH.md."""
    xx=x*x
    j=1-xx
    L=2+e*xx
    J=L-delta*xx
    K=1-z*xx
    A=((J**2*(1-z)+j*xx)/K).sqrt()
    G=(J*(1-z)+j)/K
    W=A+x*G
    d=x**3+K*W
    if ratio and z>F(3,16) and z*W>x and (ratio*(z*W-x))**3*d**2>A**3:
        return None
    # omega=(zW-x)/(zW), restricted to the physical range [0,1].
    zw=z*W
    if zw.hi < x.lo:return None
    om=cap_interval(max(0,UNIT+(-x.hi*UNIT//zw.lo) if zw.lo>0 else 0),
                    min(UNIT,UNIT-x.lo*UNIT//zw.hi) if zw.hi>0 else UNIT)
    u0=cap_interval(max(0,(zw-x).lo,(zw*om).lo),min((zw-x).hi,(zw*om).hi))
    b=A/d
    beta=xx*u0/d
    u=1-beta
    D=d*u0/A
    theta=(G-x*u0)/(d*u)
    if not (u>0 and theta>0 and 2*x*theta<1 and D*theta<1):return 'water'
    w=theta/(1+((1-2*x*theta)*(1-D*theta)).sqrt())
    V=2*w*(1-x*w)
    den=1-2*D*x*w**2
    if not (den>0 and V>0 and 2*x*V<1 and (D+x**3*u0/A)*V<1):return 'anchor'
    if not 1-D*theta>2*x*theta:return 'split'
    # a_T/(x^2 z) with a_T=(sigma-beta)T/b, or zero if sigma <= beta.
    xi=om*W*V/A*(d**2*u*w**2/(A*den)-x)
    xi=I.raw(max(0,xi.lo),max(0,xi.hi))
    C=delta*(1+e*xx/L)/(2*(L-xx))
    B2=((L-1)*J**2+j*L*xx)/(L**2*(L-xx))
    # 1-g=x^2 C <= z x W C.
    if not G>x*W*C:return 'front base'
    post=z*(W*V+z*(x*A+J)*xi)
    margin=1-z*(L+xx)
    if not (margin>0 and post*(1+z*xx/(2*margin))<1):return 'post'
    front=W*V+(z*(x*A+J)-J/L)*xi
    if not (front>x*W*C and z*front<1):return 'front'
    gap=(1-z*front)*(front-x*W*C)-B2*xi
    if trace is not None:
        trace.update({k:v for k,v in locals().items() if isinstance(v,I)})
    if not gap>0:return 'complement'
    return None


def uniform(e,zmax=F(3,16),minh=50,maxdepth=44,ratio=None):
    xmax=I(F(1,minh)).sqrt()
    stack=[([I.raw(0,xmax.hi),I.span(0,zmax),I.span(0,1)],0)]
    counts=Counter()
    peak=0
    while stack:
        v,depth=stack.pop()
        try:failure=check(e,*v,ratio=ratio)
        except (ValueError,ZeroDivisionError):failure='division'
        counts[failure]+=1
        if failure is None:
            peak=max(peak,depth)
            continue
        if depth>=maxdepth:raise ArithmeticError((failure,v,counts))
        weights=[(s.hi-s.lo)*c for s,c in zip(v,(8,7,F(1,50)))]
        j=max(range(3),key=weights.__getitem__)
        a=v[j]
        mid=(a.lo+a.hi)//2
        assert a.lo<mid<a.hi
        for q in (I.raw(a.lo,mid),I.raw(mid,a.hi)):
            stack.append((v[:j]+[q]+v[j+1:],depth+1))
    print('PASS signed core',e,'h>=',minh,'h/k0<=',zmax,'ratio',ratio,'boxes',counts[None],
          'max depth',peak,'splits',dict(counts),flush=True)


def budget(e,ratio=F(21,5),minh=50,start=F(3,16)):
    """Rule out n >= ratio*d^(2/3) in the remaining range L<=k0<=h/start."""
    xmax=I(F(1,minh)).sqrt()
    stk=[((I.raw(0,xmax.hi),I.span(start,F(minh,2*minh+e)),I.span(0,1)),0)]
    count=peak=0
    while stk:
        (x,z,delta),dep=stk.pop()
        J=2+(e-delta)*x*x
        K=1-z*x*x
        A=((J**2*(1-z)+(1-x*x)*x*x)/K).sqrt()
        G=(J*(1-z)+1-x*x)/K
        W=A+x*G
        d=x**3+K*W
        u=z*W-x
        if u>0 and (ratio*u)**3*d**2>A**3:
            count+=1
            peak=max(peak,dep)
            continue
        if dep>=40:raise ArithmeticError((x,z,delta))
        v=[x,z,delta]
        j=max(range(3),key=lambda j:(v[j].hi-v[j].lo)*[100,100,2][j])
        a=v[j]
        mid=(a.lo+a.hi)//2
        for part in (I.raw(a.lo,mid),I.raw(mid,a.hi)):
            stk.append((v[:j]+[part]+v[j+1:],dep+1))
    print('PASS budget cutoff',e,'h>=',minh,'ratio',ratio,'z>=',start,
          'boxes',count,'max depth',peak,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use normal Python')
    import sys
    for e in (0,-1):
        if sys.argv[1:]:
            uniform(e,F(sys.argv[1]))
        else:
            budget(e,F(7,2),start=F(1,4))
            uniform(e,F(1,4),ratio=F(7,2))
