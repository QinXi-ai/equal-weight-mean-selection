"""Check the general, nonsymmetric three-kernel mixing identities in Q."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import isqrt,floor


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def rational_reference(P,V,D,m,center,sign):
    K=[m-1,m,m+1]
    v=V-Q(1,50)
    x=v+(P-m)**2
    p=[(x-P+m)/2,1-x,(x+P-m)/2]
    if min(p)<=0:return None
    W=[x*y for x,y in zip(K,p)]
    R=P-D
    J=P*(P-1)+v
    h2=J-(m-1)*R
    L=[(R-W[1]*center-h2)/(2*W[0]),center,(R-W[1]*center+h2)/(2*W[2])]
    amount=Q(7,10)*min(W[0]*L[0]**2,W[2]*L[2]**2)
    if amount<Q(1,50):return None
    norm=10**8
    rad=[l*l-r*amount/w for l,r,w in zip(L,[1,-2,1],W)]
    Z=[s*Q(isqrt((a*norm*norm)//1),norm) for s,a in zip(sign,rad)]
    # Use rational Z and rederive a nearby reference distribution from
    # the exact three differences L^2-Z^2. This does not require radicals.
    nu=[l*l-z*z for l,z in zip(L,Z)]
    W=[r/n for r,n in zip((1,-2,1),nu)]
    assert min(W)>0
    a0=sum(w/k for w,k in zip(W,K))
    W=[w/a0 for w in W]
    j=dot(W,[k-1 for k in K])
    theta=[w*(k-1)/j for k,w in zip(K,W)]
    scale=dot(theta,L)
    if scale<=0:return None
    L=[l/scale for l in L]
    Z=[z/scale for z in Z]
    nu=[n/scale**2 for n in nu]
    d=sum(W)-dot(W,L)
    if d<=0:return None
    omega=[(sum(W)*t-w)/d for w,t in zip(W,theta)]
    assert sum(theta)==dot(theta,L)==dot(omega,L)==1
    assert sum(omega)==dot(theta,nu)==dot(omega,nu)==0
    assert nu[0]>0>nu[1] and nu[2]>0
    return L,Z,nu,theta,omega


def trial(d,n,T,sign,stats):
    b=Q(d+1-n,d)
    eta=1-b
    kap=2*b-1-b/n
    g=lambda z:eta-kap*z/(1-2*z)
    x=[T/d-Q(1,50),T/d,T/d+Q(1,50)]
    m=[1,d-2,1]
    I=range(3)
    pairs=list(product(I,repeat=2))
    rows=lambda B:[sum((m[j]-(i==j))*B[i,j] for j in I) for i in I]
    p=[z*(1-g(z)) for z in x]
    H=T-dot(m,p)
    G=H/T
    U=1-b/n-2*G
    X=[z/T for z in x]
    h=[G-g(z) for z in x]
    law=[a*y for a,y in zip(X,m)]
    Xi=T*dot(law,[a*a for a in h])
    P=dot(m,p)
    D=H-b*(1-T/n)
    V=b*T*(1-T/n)-H**2
    J=P*(P-1)+V
    R=rational_reference(P,V,D,round(P),Q(1),sign)
    if not R:return False
    L,Z,nu,theta,omega=R
    a=dot(Z,omega)
    r=dot(Z,theta)-a
    if not r:return False
    chi=(Z[0]-a*L[0]-r)/(nu[0]*r)
    assert all(z==a*l+r*(1+chi*t) for z,l,t in zip(Z,L,nu))
    c=dot(law,[v/(1-2*z) for v,z in zip(h,X)])/(1+dot(law,[1/(1-2*z) for z in X]))
    f=[(v-c)/(1-2*z) for v,z in zip(h,X)]
    e=[v-u for v,u in zip(h,f)]
    W={(i,j):x[i]*x[j]*(U+h[i]+h[j]) for i,j in pairs}
    M={(i,j):x[i]*x[j]*(chi*(e[i]+e[j])+(f[i]*f[j]-a/r*(f[i]*e[j]+f[j]*e[i])
                   +(a*a-1)/(r*r)*e[i]*e[j])/U) for i,j in pairs}
    assert dot(m,rows(W))==J
    S=dot(m,rows(M))
    m0=max(X)
    A=max(x)*(Xi/(1-2*m0)**2+T*c*c)
    B=m0-1+8*m0*abs(a/r)+max(0,(a*a-1)/(r*r))*m0+9*m0*m0*max(0,(1-a*a)/(r*r))
    edge=2*max(0,-chi)*(1-2*min(x))**2*Xi/kap+max(0,B)*A/U
    assert S<=edge
    assert dot(m,[v*(T-v)*u for v,u in zip(x,e)])==-dot(m,[v*v*u for v,u in zip(x,h)])
    weights=[P*t-D*w for t,w in zip(theta,omega)]
    if min(weights)<=0:return False
    pm=[Q(0)]*3
    full={ij:Q(0) for ij in pairs}
    actual=raw=extra=bound=Q(0)
    alpha=beta=gamma=Q(0)
    for w,t,om,l,z,v in zip(weights,theta,omega,L,Z,nu):
        rz=(z-a*l)/r
        bz=(l-a*z)/r
        first=[U+l*ff+rz*ee for ff,ee in zip(f,e)]
        second=[z*ff+bz*ee for ff,ee in zip(f,e)]
        assert rz==1+chi*v
        if not all(t0>abs(u) for t0,u in zip(first,second)):return False
        edges={(i,j):x[i]*x[j]*(first[i]*first[j]-second[i]*second[j])/U for i,j in pairs}
        for i,j in pairs:
            assert edges[i,j]==W[i,j]+(l-1)*x[i]*x[j]*(f[i]+f[j])+v*M[i,j]
        norm=dot(m,rows(edges))
        assert norm==J+v*S and norm>0
        q=1+J*t/w
        k=floor(q)
        if k<2 or k+1>n:return False
        alpha+=t/(k*(k+1))
        beta+=t/(k+1)
        gamma+=om/(k+1)
        center=round(P)
        bound+=max(0,v)*w*max(Q((h-center)**2,h*center**2) for h in [k,k+1])
        erows=rows(edges)
        for j,coef in [(k,k+1-q),(k+1,q-k)]:
            a0=coef*w/j
            prob=a0*norm/J
            raw+=a0
            actual+=prob
            extra+=a0*v
            for i in I:pm[i]+=prob*j*erows[i]/norm
            for ij in pairs:full[ij]+=prob*j*(j-1)*edges[ij]/norm
    assert pm==p and full==W and actual==raw+extra*S/J
    assert 0<=extra<=bound
    assert 1-raw==1+alpha*J-2*beta*P+2*gamma*D
    if 1-raw<edge*bound/J:return False
    assert 0<actual<=1
    # Verify the cancellation of cubic terms after multiplying by 1-2T/d.
    loss=T*g(T/d)-H
    f0=1-2*gamma*b
    f1=alpha*(b-1)-2*beta+2*gamma*b/n
    c=alpha+2*beta+2*gamma
    quad=alpha*(1-b/n)-2*f1/d-c*(1-b/n)/d-2*alpha*eta-4*alpha*loss/d
    lin=f1-2*f0/d+c*eta+(2*alpha+2*c/d)*loss
    assert (1-raw)*(1-2*T/d)==quad*T*T+lin*T+f0-c*loss
    stats['profiles']+=1
    stats['positive_shift']+=S>0
    stats['ordered_pairs']+=6*d*(d-1)
    return True


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Do not use -O')
    stats=Counter()
    for d,n in ((100,25),(106,26),(150,34),(151,34),(169,37),(194,41),(207,43)):
        for k in range(60,70,2):
            for signs in [(-1,1,1),(1,-1,1),(1,1,1)]:
                trial(d,n,Q(n*k,100),signs,stats)
    assert stats['positive_shift']>0
    print('PASS skew quadratic correction',dict(stats))
