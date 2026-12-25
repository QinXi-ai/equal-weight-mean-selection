"""Uniform dyadic guard for all h>=3 and all two-size mixture probabilities.

Variables x=1/sqrt(h) and pi are closed intervals, endpoints included.
Scale each expression before interval evaluation to avoid divisions by x or pi.
"""
from fractions import Fraction as F
from collections import Counter
from outward import I, UNIT


def check(x,p,delta,cut=None):
    assert delta in (-1,0,1)
    q=1-p
    weights=(p,q)
    gaps=(-2,delta)
    l=[2+a*x**2 for a in gaps]
    b=[2+(a-1)*x**2 for a in gaps]
    r=[2+(a+1)*x**2 for a in gaps]
    y=[t/v for t,v in zip(b,r)]
    T=[((v-1)/u).sqrt() for v,u in zip(r,l)]
    Z=[s*t for s,t in zip(y,T)]
    rho=[b[i]/l[i] for i in range(2)]
    def avg(f):
        return sum(weights[i]*f(i) for i in (0,1))
    # Convex combinations with common endpoint bounds.
    def mix(a,b):
        v=p*a+q*b
        return I.raw(max(v.lo,min(a.lo,b.lo)),min(v.hi,max(a.hi,b.hi)))
    Y=mix(y[0],y[1])
    e=[(1-x**2)*b[i]**2/(l[i]*r[i]) for i in range(2)]
    E=mix(e[0],e[1])
    K=mix(rho[0],rho[1])
    c=mix(rho[0]/r[0],rho[1]/r[1])/K
    size=delta+2
    dr=2*size/(r[0]*r[1])
    R=[-q*dr,p*dr]
    H=mix(Z[0]**2,Z[1]**2)
    V=(H-x**6*p*q*dr**2).sqrt()
    N=[(V*Z[i]-x**3*R[i]*Z[1-i])/H for i in (0,1)]
    if not (V>0 and N[0]>0 and N[1]>0):return 'coefficients'
    ratio=x*(V+E*c/V)/Y
    if not ratio<1:return 'domain'
    if not N[0]>N[1]*ratio:return 'second zero'
    if not N[0]*T[1]>x:return 'second slope'
    first=V*T[0]*T[1]*y[0]*y[1]*size
    second=x*(b[0]*T[0]*R[1]*Z[0]-b[1]*T[1]*R[0]*Z[1])
    if not first+second>x*size*H:return 'slack'
    D=[(a+1)/(r0*t) for a,r0,t in zip(gaps,b,T)]
    d=mix((gaps[0]+1)/r[0],(gaps[1]+1)/r[1])/V
    if not (-1<x**3*d and x**3*d<1):return 'tangent'
    u=[(D[i]-N[i]*d)/(N[1-i]-x**3*D[i])for i in (0,1)]
    s=[1+x**3*t for t in u]
    if not s[0]>0 or not s[1]>0:return 'orientation'
    diff=(1-x**2)*size*(4/(r[0]*r[1])-1/(l[0]*l[1]))
    if not (u[1]-u[0])*E>x*diff:return 's/E'
    if not u[1]-u[0]>x**3*(D[1]**2*s[1]-D[0]**2*s[0]):return 'k*s'
    # E=j(2P-hK), hence E/(2j)=P-hK/2. No division by x.
    if not Z[1]>x**2*D[1]*s[1]*(Y-K/2):return 'second position'
    if cut is not None:
        # Upper interval u <= K*(l_2-cut). Check that z_1(f_0)>=0
        # using v/u >= (G-u)/A. The unscaled G-u has order one.
        assert delta in (-1,0)
        gap=p*rho[0]*size/(r[0]*c*K)
        gu=K*(cut-gap)-(1-x**2)*(p*(size-gap)/l[0]-q*gap/l[1])
        if not gu>0:return 'upper domain'
        left=gu*c*(Z[0]-x**2*D[0]*s[0]*Y)
        right=V*(d*Z[0]-D[0]*s[0]*V)
        if not left>right:return 'upper first position'
        if not K*(l[1]-cut*x**2)>Y:return 'contains contact'
    return None


def uniform(delta,upper=I(F(1,3)).sqrt(),depth_limit=25,cut=None):
    todo=[(I.raw(0,upper.hi),I.raw(0,UNIT),0)]
    counts=Counter();peak=0
    while todo:
        x,p,k=todo.pop()
        try:label=check(x,p,delta,cut)
        except (ValueError,ZeroDivisionError):label='denominator'
        counts[label]+=1
        peak=max(peak,k)
        if label is None:continue
        if k>=depth_limit:raise ValueError((delta,x,p,k,label,counts))
        if 2*(x.hi-x.lo)>=p.hi-p.lo:
            m=(x.lo+x.hi)//2
            todo.append((I.raw(x.lo,m),p,k+1))
            todo.append((I.raw(m,x.hi),p,k+1))
        else:
            m=(p.lo+p.hi)//2
            todo.append((x,I.raw(p.lo,m),k+1))
            todo.append((x,I.raw(m,p.hi),k+1))
    print('PASS uniform two-size guard',delta,counts[None],'boxes depth',peak,'splits',dict(counts),flush=True)
    return counts[None]


def tests():
    if not __debug__:raise RuntimeError('Run without -O')
    for d in (-1,0,1):uniform(d)


if __name__=='__main__':tests()
