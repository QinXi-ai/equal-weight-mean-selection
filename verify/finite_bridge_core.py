"""Rational guard for the L-1,L terminal construction.

Quantities and normalization follow FINITE_BRIDGE_ZH.md.  This script checks
only the scalar estimates.  The identities are checked separately against the
unscaled formulas.  No optimizer or floating-point acceptance decision.
"""
from collections import Counter
from fractions import Fraction as F
from outward import I, UNIT


TOP = F(19,25)


def overlap(a,b):
    return I.raw(max(a.lo,b.lo),min(a.hi,b.hi))


def convex(p,a,b):
    return I.raw(max(min(a.lo,b.lo),(p*a+(1-p)*b).lo),
                 min(max(a.hi,b.hi),(p*a+(1-p)*b).hi))


def constants(e,x,delta):
    # x=1/L, e=L-2h.  The two candidate sizes are L-1,L.
    H=(1-e*x)/2
    b1,b2=1-2*x,1-x
    L1,L2=1-x,I(1)
    R1,R2=I(1),1+x
    rho1,rho2=b1/L1,b2
    den=b2**2+x*(1-3*x)*(1-delta)
    dp=den/(b2*b2)                        # delta / pi_1
    dq=den/(R2*b1)                        # (1-delta) / pi_2
    p=overlap(delta/dp,1-(1-delta)/dq)
    p=overlap(p,I.span(0,1))
    q=1-p
    K=b2-p*x**2/b2
    T1=(H*(R1-H)/L1).sqrt()               # T_i/sqrt(L)
    T2=(H*(R2-H)/L2).sqrt()
    Z1=b1*T1/R1                           # Z_i/sqrt(L)
    Z2=b2*T2/R2
    H0=convex(p,Z1**2,Z2**2)
    d=2*H/R2                                # L*(Y_2-Y_1)
    V=(H0-x**3*p*q*d**2).sqrt()            # V/sqrt(L)
    N1=(V*Z1+q*d*x*x.sqrt()*Z2)/H0
    N2=(V*Z2-p*d*x*x.sqrt()*Z1)/H0
    return H,b1,b2,K,T1,T2,Z1,Z2,V,N1,N2,p,q,d,dp,dq,H0


def terminal(e,x,delta,record=None):
    """TWO_SIZES: (8), and the additional upper-cut inequalities."""
    (H,b1,b2,K,T1,T2,Z1,Z2,V,N1,N2,p,q,d,dp,dq,H0)=constants(e,x,delta)
    h=x.sqrt()
    if not (V>0 and N1>0 and N2>0):return 'coeff'
    r1,r2=I(1),1+x
    a1,a2=e-1,e
    l1,l2=1-x,I(1)
    Y1,Y2=H*b1/r1,H*b2/r2
    P=convex(p,Y1,Y2)
    E1,E2=H*(H-x)*b1**2/(l1*r1),H*(H-x)*b2**2/(l2*r2)
    E=convex(p,E1,E2)
    j=1+(1-delta)*x
    ratio=h*(V+E/(V*j))/P
    if not (ratio<1 and N1>N2*ratio and N1*T2>h):return 'domain'
    # C>0, divide by p*q*d and multiply by x^(3/2)*H0.
    if not (V*Z1*Z2+h*d*(p*b1*T1*Z1+q*b2*T2*Z2)>h*H0):
        return 'slack'
    D1=(1+a1)/(b1*T1)
    D2=(1+a2)/(b2*T2)
    d0=convex(p,(1+a1)/r1,(1+a2)/r2)/V
    if not (-1<x*h*d0 and x*h*d0<1):return 'slope'
    u1=(D1-N1*d0)/(N2-x*h*D1)
    u2=(D2-N2*d0)/(N1-x*h*D2)
    s1,s2=1+x*h*u1,1+x*h*u2
    if not (s1>0 and s2>0):return 'orientation'
    diff=H*(H-x)*(4/(r1*r2)-1/(l1*l2))
    if not ((u2-u1)*E>h*diff and
            u2-u1>x*h*(D2**2*s2-D1**2*s1)):return 'ratio'
    if not Z2>x*D2*s2*(P-H*K/2):return 'lower'
    # G=K G(k), V=c A. Normalize G by L and A by L^(3/2).
    G=P+V**2*(j-x)/P
    if not (P<K*TOP and K*TOP<G and K*TOP<b2):return 'upper'
    if not (G-K*TOP)*(Z1-x*D1*s1*P)>x*V*j*(d0*Z1-D1*s1*V):
        return 'cut'
    if record is not None:
        slack=V*Z1*Z2+h*d*(p*b1*T1*Z1+q*b2*T2*Z2)-h*H0
        record.append((V,N1,N2,p,q,d,dp,dq,H0,slack,ratio,s1,s2,diff,G,
                       E,Y1,Y2,D1,D2,d0,P,K))
    return None


def frozen(e,x,delta,t,y,mixed,record=None):
    (H,b1,b2,K,T1,T2,Z1,Z2,V,N1,N2,p,q,d,dp,dq,H0)=constants(e,x,delta)
    sx=x.sqrt()
    r2=1+x
    J=1+(1-delta)*x
    j=H-x
    if not (N1>0 and N2>0 and K>0):return 'coeff'
    c=x/J
    Kt=b2-p*(1-t)*x**2/b2
    P=H*(1-c)
    Dg=dp*(1-H)/b2+j*(1-(delta+1)*x)*(1-t)/(b2**2*Kt)
    g=1-x*p*Dg
    if mixed and not g>TOP:return 'cut'
    if y>g:return None
    y=I.raw(y.lo,min(y.hi,g.hi))
    # r=f_k(Ly)/(c A_k), u=y-P r.
    R=H*(g-P)
    if not (R>0 and R>c*g*g):return 'domain'
    gy=overlap(g-y,I.span(0,1))
    r=2*y*gy/(R+(R*(R-4*c*y*gy)).sqrt())
    u=y-P*r
    if not (u>0 and r<2):return 'u'
    # F20=F_2(w=0)/(pi_1*x).  The division by pi_1 was done exactly.
    Dy=H*dp/(r2*J)
    S2=Dy*r-(1-t)*u/b2**2
    F20=(Dg*(y-H*r+H*c*r**2)+H*x*Dy*r*(1-c*r)
         -H*x*dp*(1-H/r2)*r**2/(r2*J)
         +x*(1-2*y)*S2-p*x**3*S2**2)
    if not F20>0:return 'F20'
    m20=y+p*x**2*S2
    z20=T2*r/r2
    A2=b2*(sx*(2*m20-1)+(T2-2*x*z20)*N1)
    if not A2>0:return 'A2'
    w=2*b2**2*F20/(A2+(A2**2+4*p*(1-N1**2)*x**2*b2**2*F20).sqrt())
    # A2-A1, multiplied by sqrt(x).  The O(L^(3/2)) terms cancel.
    da=V*Z1*Z2/H0+sx*((d-1)+2*t*u+d*q*x*Z2**2/H0)
    W0=Kt*dq*(1-3*x+2*H*x)/b2**2
    gap=W0-da*w/u
    # x*A, where A=-(D+Kt U)/(L-1)-b_1+2(Kt U+Y_1 r)-t U/L.
    aa=(2*y-1+2*x-j*(1-(delta+1)*x)/b2
        -2*x*(1+p*(1-t)*x/b2)*y-x*Kt*u/b2-t*x*u
        +2*H*x**2*r*(-(2-delta)+p*(1-t)*(1-delta*x)/b2)/J)
    if not aa>0:return 'A'
    if not gap>0 and not q*x*gap+t*aa>0:return 'gap'
    F1=x*u*(q*x*gap+t*aa)/b1**2
    z2=z20+p*x*w*N1/b2
    z1=T1*r-q*x*w*N2/b1
    if not (2*x*z1<T1 and 2*x*z2<T2):return 'smaller'
    if mixed:
        a0=((1-t)*(1-p*x/b2)*u/b1+H*r/J-q*sx*w/b1)
        m1=y+x*a0
        if not (a0>0 and m1<F(89,100) and z1>0):return 'first'
        if not u<F(58,100):return 'omitted'
        s=m1*(1-m1)
        q1=1-F(6,5)*F1/s
        q2=z1*(T1+(T1**2-4*x*s).sqrt())/(2*s)
        if not K*u<F(7,10)*b1*I.raw(max(q1.lo,q2.lo),UNIT):
            return 'regression'
    else:
        # At the root z1 may turn negative.  At z1=0 one has
        # m1=y-r*(sqrt(x)*T1/N2-x*H/J).
        diff=sx*T1/N2-x*H/J
        if not (diff>0 and y>r*diff):return 'clip'
    if record is not None:
        record.append((g,r,u,F20,w,da,W0,aa,F1,z1,z2,N1,N2))
    return None


def check_box(kind,e,v):
    try:
        if kind=='terminal':return terminal(e,*v)
        if kind=='cut':return frozen(e,*v,I(TOP),True)
        return frozen(e,*v[:2],I(1),v[2],False)
    except (ValueError,ZeroDivisionError):return 'denominator'


def verify(kind,e,limit=46,lo=F(1,100),hi=None,verbose=True):
    if hi is None:hi=F(1,8+e)
    v=[I.span(lo,hi),I.span(0,1)]
    scales=[8,1]
    if kind=='cut':
        v+=[I.span(0,1)]
        scales+=[1]
    elif kind=='high':
        v+=[I.span(TOP,1)]
        scales+=[4]
    todo=[(v,0)]
    counts=Counter()
    peak=0
    while todo:
        v,n=todo.pop()
        label=check_box(kind,e,v)
        counts[label]+=1
        if label is None:
            peak=max(peak,n)
            continue
        if n>=limit:raise ArithmeticError((kind,e,v,label,n,counts))
        weights=[(b.hi-b.lo)*a for b,a in zip(v,scales)]
        i=max(range(len(v)),key=weights.__getitem__)
        b=v[i]
        mid=(b.lo+b.hi)//2
        for piece in (I.raw(b.lo,mid),I.raw(mid,b.hi)):
            todo.append((v[:i]+[piece]+v[i+1:],n+1))
    if verbose:
        print('PASS',kind,'e',e,'accepted',counts[None],'depth',peak,
              'splits',dict(counts),flush=True)
    return counts[None]


if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Do not use -O')
    args=sys.argv[1:] or ('terminal','high','cut')
    for kind in args:
        assert kind in ('terminal','high','cut')
        for e in (-1,0):verify(kind,e)
