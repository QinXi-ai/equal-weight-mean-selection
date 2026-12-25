"""Outward dyadic proof for the upper face of the short two-size flow.

Use normal Python. Variables x=1/L, u=2*w, s=delta-u and the mean y.
Expressions at x=0 are evaluated after algebraic cancellation.
"""
from collections import Counter
from fractions import Fraction as F
from outward import I,UNIT


def positive_part(a):
    return I.raw(max(0,a.lo),max(0,a.hi))


def check(e,x,u,s,y,top=F(9,10),audit=None):
    w=u/2
    v=1-w
    s=s+3*u*x
    delta=u+s
    Hh=(1-e*x)/2
    Hj=Hh-x
    J=1-delta*x
    q=1-2*x
    rho=1-x
    rho1=1-x/q
    boost=F(3,2)-u
    Z=16*w*v*(1+x*boost)**2
    z=u/q+Z*x
    K=rho-z*x**2
    # b^2=A^2/L^3=1/4+x*b0
    D=(1-e*e)*x/4+(1-e*e*x**2)*(2-delta*x)*delta/(4*rho)
    b0=I(F(1,2))+x/4-D-Hh*Hj*(J**2-x**2)*z/(K*rho)
    b=(I(F(1,4))+x*b0).sqrt()
    b1=b0/(b+F(1,2))
    # H=L-G = (delta+u)/2 + x*H1
    z1=2*u/q+Z
    D1=F(1-e*e,4)+delta*(2-delta-e*e*x*(2-delta*x))/(4*rho)
    Q1=-F(1+e,2)+e*(e+2)*x/4+Hh*Hj*(-2*delta+(delta**2-1)*x)+(2-x+z*x*rho)/4
    b01=I(F(1,4))-D1-Q1*z/(K*rho)-z1/4
    h1=-F(2+e,2)-Hj*(delta+1)+(2-x+z*x*rho)/2
    H1=delta*(1+e)/(2*rho)+h1*z/(K*rho)+z1/2
    H=(delta+u)/2+x*H1
    g=1-x*H
    if not (g>top and b**2>x and K>0):return 'domain'
    # a(y)/sqrt(x)=y*D0
    D0=2*(g-y)/(b+(b**2-4*x*y*(g-y)).sqrt())
    R1=3-u-delta/2-F(1,10)
    r1=1+x*R1
    sig1=w*rho1
    sig2=v*rho
    r2=((K-sig1*r1**2)/sig2).sqrt()
    R2=(-Z*x**2-sig1*R1*(2+x*R1))/(sig2*(1+r2))
    R21=(-Z*x+2*w*x/q*R1*(2+x*R1)-w*rho*R1*(R1-R2))/(sig2*(1+r2))
    N1=(rho/(K*rho1)).sqrt()
    N2=(rho1/(K*rho)).sqrt()
    # ((N_i)^2 - 1)/x without division by x
    E1=(rho/q+z*x*rho1)/(K*rho1)
    E2=(rho-2*x/q+z*x*rho)/(K*rho)
    for dim,r,R,n,t,other,unit in (
            (2,r1,R1,N1,E1,R2,-4*v),(0,r2,R2,N2,E2,R1,4*w)):
        scale=1-dim*x
        if not scale>top:return 'capacity'
        offset=unit*(other*n+t/(n+1)+boost*n*(1+x*other))
        qstar=unit+x*offset
        M=R*D0+qstar
        W=D0+x*M
        if not (W>0 and 2*x.sqrt()*y*W<scale):return 'smaller root'
        G1=H1-unit*(b1-R/2)/r-b*offset/r+y*M*(W+D0)
        S=b*(dim-R+x*dim*R)/(scale*r)+(s/2+x*G1)/(scale*W)
        S1=((b1-(R-dim-x*dim*R)/2)*(dim-R)+b*dim*R)/(scale*r)+G1/(scale*W)
        first=I(F(1,20)) if dim else -s/(4*v)-w/(20*v)-x*R21/2
        diff=first+s*(1/(2*scale*W)-F(1,4))+x*(b01+S1+(2*b1+S)*S-1/(4*scale))
        direct=b0+(2*b+x*S)*S+F(dim-2,4)-x/(4*scale)
        diff=I.raw(max(diff.lo,direct.lo),min(diff.hi,direct.hi))
        if audit is not None:
            audit.append((K,b,g,r,qstar,y/scale,x.sqrt()*y*W/scale,diff))
        if dim==0:
            diff+=(1-x)*((top-F(1,2))**2+positive_part(F(1,2)-y)**2)
        if not diff>0:return 'skip' if dim else 'full'
    return None


def boxes(e,L,top=F(9,10),limit=44):
    todo=[((I.span(0,F(1,L)),I.span(0,1),I.span(0,1),I.span(0,top)),0)]
    count=Counter()
    peak=0
    while todo:
        v,d=todo.pop()
        if v[1].lo+v[2].lo>UNIT:continue
        v=list(v)
        a0=(UNIT-v[2].lo)*UNIT//(UNIT+3*v[0].lo)+1
        if v[1].lo>a0:continue
        v[1]=I.raw(v[1].lo,min(v[1].hi,UNIT-v[2].lo,a0))
        a1=UNIT-v[1].lo-3*v[0].lo*v[1].lo//UNIT
        if v[2].lo>a1:continue
        v[2]=I.raw(v[2].lo,min(v[2].hi,a1))
        try:reason=check(e,*v,top)
        except (ValueError,ZeroDivisionError):reason='division'
        count[reason]+=1
        if reason is None:
            peak=max(peak,d)
            continue
        if d>=limit:raise ArithmeticError((e,L,top,v,reason,count))
        widths=[a.hi-a.lo for a in v]
        weights=(widths[0]*L//10,widths[1],widths[2],widths[3]*3)
        j=max(range(4),key=weights.__getitem__)
        a=v[j]
        mid=(a.lo+a.hi)//2
        for part in I.raw(a.lo,mid),I.raw(mid,a.hi):
            todo.append((v[:j]+[part]+v[j+1:],d+1))
    print('PASS intermediate faces',e,L,top,'boxes',count[None],
          'depth',peak,dict(count),flush=True)


if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Use normal Python')
    for e in (0,-1):boxes(e,int(sys.argv[1]) if sys.argv[1:] else 100)
