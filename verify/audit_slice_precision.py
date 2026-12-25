"""Independent exact matrix and scalar identities, using only fractions."""
from fractions import Fraction as F
from random import Random
from audit_precision import (bil,diag,eye,had,inverse,main_diag,mul,plus,
                             positive,scale,tr,vec)
from itertools import product

def pair(x,y=None):
    return mul(tr([x]),[x if y is None else y])

def trace(A):
    return sum(main_diag(A))

def norm2(x):
    return sum(t*t for t in x)

def columns(V):
    return list(map(sum,V))

def binary_samples(m,n,seed):
    # Choose original rational counts first and choose b by sum p_i=n.
    rng=Random(seed)
    w=[rng.randint(90,110)for i in range(m)]
    x=[F(n*t,sum(w))for t in w]
    assert max(x)<F(1,2)
    W=sum(t*t/(1-2*t)for t in x)
    b=(n+W)/(n+(2-F(1,n))*W)
    g=[(1-b-(1-b/n)*t)/(1-2*t)for t in x]
    h=[t*y for t,y in zip(x,g)]
    p=[t-y for t,y in zip(x,h)]
    V=plus(plus(diag([b*t for t in x]),pair(x),-b/n),pair(h),-1)
    D=[b*t for t in x]
    F0=sum(t*y*y for t,y in zip(x,g))/b
    G=scale(pair(g),1/(b*b*(1-F0)))
    return p,V,D,G

def clique_instance(k,weights,scores):
    # Normalize the Lorentz products and then center their first coordinate.
    m=len(weights)
    y=[F(t,sum(weights)) for t in weights]
    r=len(scores[0])
    zbar=mul([y],scores)[0]
    B=norm2(zbar)
    assert B<1
    raw=mul(scores,tr(scores))
    W=[[a*b*(1-v)for b,v in zip(y,row)]for a,row in zip(y,raw)]
    q=F(k*(k-1))/(sum(map(sum,W))-trace(W))
    p=[q*(sum(row)-row[i])/(k-1) for i,row in enumerate(W)]
    V=plus(scale(W,q),pair(p),-1)
    for i in range(m):
        V[i][i]=p[i]*(1-p[i])
    zc=[[a-b for a,b in zip(row,zbar)] for row in scores]
    ids=[1-t for t in vec(scores,zbar)]
    t=[a*b/(1-B) for a,b in zip(y,ids)]
    assert sum(t)==1
    # Gram of the new vectors. No square roots needed.
    M=plus(scale(eye(r),1-B),pair(zbar))
    C=diag([1/a for a in ids])
    H=mul(C,zc,M,tr(zc),C)
    assert not any(vec(H,t))
    assert W==[[(1-B)*a*b*(1-v)for b,v in zip(t,row)]for a,row in zip(t,H)]
    f=[a*(1-h)for a,h in zip(t,main_diag(H))]
    L=1-sum(a*b for a,b in zip(t,f))
    c=F(k*(k-1))/L
    D=[k*a*(1-k*b)/L for a,b in zip(t,f)]
    T=sum(D)
    assert min(D)>0 and T==k*(1-F(k-1)*(1-L)/L)
    # V = C_D + D u u' D - D Z Z' D
    u=[a/b-1/T for a,b in zip(t,D)]
    U=scale(pair(u),c*T/(k*k))
    Z=scale(mul(diag([a/b for a,b in zip(t,D)]),H,
                diag([a/b for a,b in zip(t,D)])),c)
    assert not any(vec(U,D)) and not any(vec(Z,D))
    J=plus(Z,U,-1)
    assert V==plus(plus(diag(D),pair(D),-1/T),mul(diag(D),J,diag(D)),-1)
    # Restricted inverse. Use the two orders of the updates independently.
    eff=mul(inverse(plus(eye(m),mul(J,diag(D)),-1)),J)
    neg=scale(U,1/(1+sum(x*y for x,y in zip(D,main_diag(U)))))
    temp=plus(diag(D),mul(diag(D),neg,diag(D)),-1)
    pos=mul(plus(eye(m),mul(neg,diag(D)),-1),
            inverse(plus(eye(m),mul(Z,temp),-1)),Z,
            plus(eye(m),mul(diag(D),neg),-1))
    assert eff==plus(pos,neg,-1)
    assert mul(V,plus(diag([1/q for q in D]),eff),V)==V
    return p,V,D,eff

def differential(p,V,D,G,a,seed):
    rng=Random(seed)
    m=len(p)
    S=trace(V)
    assert S>F(5,2) and sum(p).denominator==1
    j=a*(1-F(5,2)/S)**2
    J=scale(G,1/j)
    jp=5*a*(1-F(5,2)/S)/S**2
    jpp=5*a*(F(15,2)/S-2)/S**3
    X=diag([1/t for t in D])
    prec=plus(X,G)
    assert not any(columns(V))
    assert main_diag(V)==[q*(1-q)for q in p]
    assert mul(V,prec,V)==V
    M=had(V,V)
    positive(M)
    Mi=inverse(M)
    Q=[[F(rng.randint(-4,4),7) for _ in p] for _ in p]
    Q=plus(Q,tr(Q))
    W=plus(Q,diag(vec(Mi,main_diag(mul(V,Q,V)))),-1)
    R=mul(V,W,V)
    assert not any(main_diag(R))
    H=plus(diag(D),V,-1)
    E=[1-2*t for t in p]
    for rep in range(2):
        z=[F(rng.randint(-3,3),5) for _ in p]
        v=vec(V,z)
        d=sum(t*y for t,y in zip(E,v))
        x=vec(Mi,[-t*y-jp*d*q for t,y,q in zip(E,v,main_diag(mul(V,J,V)))])
        delta=plus(diag(x),J,jp*d)
        first=scale(mul(V,delta,V),-1)
        assert main_diag(first)==[t*y for t,y in zip(E,v)]
        C=plus(scale(mul(V,delta,V,delta,V),2),mul(V,J,V),2*jp*norm2(v)-jpp*d*d)
        xx=vec(Mi,[t+2*y*y for t,y in zip(main_diag(C),v)])
        second=plus(C,mul(V,diag(xx),V),-1)
        assert main_diag(second)==[-2*y*y for y in v]
        direct=bil(Q,v)+trace(mul(Q,second))/2
        rhs=bil(R,z)+trace(mul(R,delta,V,delta))+(jp*norm2(v)-jpp*d*d/2)*trace(mul(R,J))
        assert rhs==direct
        assert trace(mul(R,diag(x),V,diag(x)))==-trace(mul(R,diag(x),H,diag(x)))
        # Both first and second derivative identities for the restricted inverse.
        P=plus(eye(m),[[F(-1,m)]*m for _ in p])
        assert not any(any(row)for row in mul(P,plus(mul(prec,first),mul(delta,V))))
        d2=plus(diag(xx),J,jpp*d*d-2*jp*norm2(v))
        test=plus(plus(mul(prec,second),mul(delta,first),2),mul(d2,V))
        assert not any(any(row)for row in mul(P,test))

def onset():
    num=0
    for k in (4,5,10,19,51,101,800,4000):
        x=F(1,k)
        n=F(k*k)
        r=12+54*x
        D=1+3*x+r*x*x
        Q=(D-2*x)*(D-4*x)
        m=D/(2*x**3)
        assert m==F(k**3+3*k*k,2)+6*k+27
        t=n/m
        b=(m-n)/(m-1)
        a=1-2*t
        eta=1-b
        c=n*eta**2/(4*b*a)
        assert (1-c)/x**2==(25+108*x+(r*r-1)*x*x-2*x*Q/D)/((1-2*x**3/D)*Q)
        assert eta**2/(4*b*b*a*a*x*x)==(1-x*x)**2*D**2/Q**2
        tau=2*t*(1-t)
        sigma=eta/a
        q=tau*(1+sigma)
        z=b*tau
        assert q*(1-q)==z-(b/n+sigma*sigma)*tau*tau
        for i,l in product(range(21),range(21)):
            y=F(i,20)
            v=F(l,20)
            w=v*t
            g=(1-b-(1-b/n)*w)/(1-2*w)
            u=a*v/(1-2*t*v)
            s=y*eta/a
            val=(m*w*(g+s)**2-n*s*s)/b
            rhs=c*(1-4*(u-F(1,2))**2-4*(1-u)*(y-u)**2/(a+2*t*u))
            assert rhs==val and rhs<=c*(1-F(28,27)*(y-F(1,2))**2)
            num+=1
    print('PASS direct scalar water and onset identities',num)

def check():
    onset()
    rng=Random(1046)
    count=0
    for m,k in [(13,5),(15,5),(17,6)]:
        differential(*binary_samples(m,k,m+1),F(9,100),78+m)
        count+=2
        y=[rng.randrange(70,111) for _ in range(m)]
        for r in [1,2]:
            z=[[F(rng.randrange(-6,7),100) for _ in range(r)]for _ in range(m)]
            res=clique_instance(k,y,z)
            differential(*res,F(7,80),m*21+r)
            count+=2
    print('PASS rational restricted inverse, derivative and Hessian tests',count)
    print('These are algebraic identity tests. They do not test theorem assumptions on every input matrix.')

if __name__=='__main__':
    check()
