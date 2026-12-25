"""Independent exact checks of size-weighted interpolations, Sections 29-30.

The geometric existence of each fixed-size law is checked separately
by the rational box verifier. No search module is imported here.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def check_moments(layers,P,J,D):
    # k, raw probability, linear amplitude, quadratic coefficient, S
    assert sum(k*p for k,p,*_ in layers)==P
    assert sum(k*(k-1)*p for k,p,*_ in layers)==J
    assert sum(k*p*l for k,p,l,*_ in layers)==-D
    assert sum(k*(k-1)*p*l for k,p,l,*_ in layers)==0
    for s in {s for *_,s in layers}:
        assert sum(k*p*n for k,p,l,n,v in layers if v==s)==0
        assert sum(k*(k-1)*p*n for k,p,l,n,v in layers if v==s)==0
    actual=[p*(1+n*s/J) for k,p,l,n,s in layers]
    assert min(actual)>=0 and sum(actual)<=sum(row[1] for row in layers)<=1
    assert sum(k*v for (k,*_),v in zip(layers,actual))==P
    assert sum(k*(k-1)*v for (k,*_),v in zip(layers,actual))==J
    # Independent formal row and edge probes, with a distinct quadratic
    # perturbation for each corner.
    for W,U in [(F(1,3),F(2,13)),(F(7,5),F(-3,17)),(F(10),F(1))]:
        row=edge=F(0)
        for prob,(k,p,l,n,s) in zip(actual,layers):
            x=(W+l*U+n*s*s)/(J+n*s)
            row+=k*prob*x
            edge+=k*(k-1)*prob*x
        assert row==(P*W-D*U)/J and edge==W


def pivot(m,P,J,D,r,s,a,b,v,u):
    q=J-(m-1)*P
    left=((m-1)*D-u*q)/(r*(a+u))
    right=((m-1)*D+a*q)/(s*(a+u))
    mid=P-left-right
    tilt=-D+a*left-u*right
    x=(v*mid-tilt)/(b+v)
    y=(b*mid+tilt)/(b+v)
    if min(left,right,x,y)<0:return False
    layers=[(k,w/k,t,F(0),F(0)) for k,w,t in
            [(m-r,left,-a),(m,x,-b),(m,y,v),(m+s,right,u)]]
    slack=1-P/m-r*left/(m*(m-r))+s*right/(m*(m+s))
    assert 1-sum(z[1] for z in layers)==slack
    if slack<0:return False
    check_moments(layers,P,J,D)
    return True


def corner(m,p,J,d,center,s):
    v=J+p-p*p
    u=v+(p-m)**2
    probs=[(u-p+m)/2,1-u,(u+p-m)/2]
    if min(probs)<=0:return None
    k=[m-1,m,m+1]
    w=[z*x for z,x in zip(k,probs)]
    # Solve the slope equations directly. Eliminate the constant
    # term in the quadratic equations using differences of moments.
    a=p-d-w[1]*center
    b=J-(m-1)*w[1]*center
    l2=(b-(m-2)*a)/(2*w[2])
    l0=(a-w[2]*l2)/w[0]
    slopes=[l0,center,l2]
    ell=[l*l for l in slopes]
    t=[(z-1)*x for z,x in zip(k,w)]
    C=(dot(t,ell)*p-dot(w,ell)*J)/(2*d*J)
    Q=(dot(w,ell)-2*C*(p-d))/p
    nu=[l*l-2*C*l-Q for l in slopes]
    if Q<=0 or nu[0]<=0:return None
    assert nu[1]<0<nu[2]
    assert dot(w,nu)==dot(t,nu)==0
    assert dot(w,slopes)==p-d and dot(t,slopes)==J
    return [(z,x,l-1,n,s) for z,x,l,n in zip(k,probs,slopes,nu)]


def corners(m,P,J,D):
    q,h=J/P,D/P
    # Make the actual point strictly interior. Neither of its
    # coordinates equals the midpoint of its enclosing interval.
    qa=[q-F(1,700),q+F(1,350)]
    ha=[h-F(1,900),h+F(1,600)]
    weight=(J-(2*m-1)*P+m*m-F(1,50))/P
    assert 0<weight*P<J-(2*m-1)*P+m*m
    layers=[]
    for j,(x,y) in enumerate(product(qa,ha)):
        gamma=abs((q-sum(qa)+x)/(qa[1]-qa[0])*(h-sum(ha)+y)/(ha[1]-ha[0]))
        p=m*m/(2*m-1+weight-x)
        for c in map(F,[1,0,2,-1]):
            local=corner(m,p,p*x,p*y,c,F(-j-1,100))
            if local:break
        if not local:return False
        layers.extend((k,gamma*P*z/p,t,n,s) for k,z,t,n,s in local)
    assert sum(z[1] for z in layers)==((2*m-1+weight)*P-J)/(m*m)
    check_moments(layers,P,J,D)
    return True


def shift_check(d,n,z,stats):
    b=F(d+1-n,d)
    beta=b/n
    g=lambda x:(1-b-(1-beta)*x)/(1-2*x)
    t=F(2*n,3*d)
    vals=[t-F(1,30),t+F(1,30)]+[t]*(d-3)
    T=sum(vals)
    H=sum(x*g(x) for x in vals)
    P=T-H
    J=P*(P-1)+b*T*(1-T/n)-H**2
    D=H-b*(1-T/n)
    q=z*(1-g(z))
    p1=sum(x*(1-beta-g(x)-g(z))/(1-g(z)) for x in vals)
    m1=(J/(1-g(z))-(T-1)*p1)/T
    part=p1-int(p1)
    j1=p1*(p1-1)+part*(1-part)
    p0=(P-q*p1)/(1-q)
    j0=(J-q*j1)/(1-q)
    mu=-q*m1*j1/(p1*j0*(1-q))
    d0=(D+q*m1)/(1-q)+mu*p0
    full=T+z
    fullH=H+z*g(z)
    fullD=fullH-b*(1-full/n)
    V=b*full*(1-full/n)-fullH**2
    shift=1-q-(beta*T+g(z)*H)/(1-g(z))
    assert m1==((full-1)*(g(z)+beta)-fullD)/(1-g(z))
    assert p1==full-fullH+shift-1
    assert p0==full-fullH-q*shift/(1-q)
    assert j0+p0-p0**2==(V-q*part*(1-part)-q*shift**2/(1-q))/(1-q)
    assert d0==(D+q*m1*(1-j1*p0/(p1*j0)))/(1-q)
    assert (1-q)*(p0*mu-d0)+q*m1==-D
    assert (1-q)*mu*j0+q*m1*j1/p1==0
    fullP=full-fullH
    fullJ=V+fullP*(fullP-1)
    s=1+p1
    shiftD=q*m1*(1-j1*p0/(p1*j0))-z*(g(z)+beta)
    for i in (1,2,3,4):
        a,c,r,t=F(-i,2),F(2,3),F((-1)**i,3),F(2*i-5,7)
        value=lambda u:a+c*u+r*int(u)*(2*u-int(u)-1)
        assert ((1-q)*(a+c*p0+r*j0+t*d0)==
                a+c*fullP+r*fullJ+t*fullD+t*shiftD-q*value(s))
        lower,upper=s-F(i,5),s+F(i,7)
        top=max([value(lower),value(upper)]+
                [value(F(k)) for k in range(int(lower)+1,int(upper)+1)])
        assert value(s)<=top
        stats['joined identities']+=1
    if z>max(vals):
        assert g(z)<0 and m1<0 and mu>0
        stats['maximum']+=1
    else:
        assert z<min(vals) and m1>0 and mu<0
        stats['minimum']+=1


def main():
    stats=Counter()
    for m,shift,var in product([8,10,11,12,15,17,19,22,26,29],
                               range(-4,5),[F(13,20),F(7,10),F(3,4)]):
        P=m+F(shift,10)
        J=P*(P-1)+var
        D=F(10+shift%3,10)
        for r,s in product([1,2],repeat=2):
            ok=pivot(m,P,J,D,r,s,F(3),F(5,2),F(3,2),F(7,4))
            if ok:
                stats['pivot']+=1
                if r!=s:stats['unequal distances']+=1
        if corners(m,P,J,D):
            stats['rectangles']+=1
            stats['corner layers']+=12
    assert min(stats['pivot'],stats['rectangles'],stats['unequal distances'])>0
    for d,n in [(53,15),(62,17),(75,20),(100,25),(150,34),(206,43)]:
        for j in range(1,8):
            shift_check(d,n,F(j,120),stats)
            shift_check(d,n,F(n,d)+F(j,80),stats)
    print('PASS',dict(stats))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    main()
