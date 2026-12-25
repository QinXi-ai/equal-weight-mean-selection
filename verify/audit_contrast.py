"""Recompute the one-contrast identities in rational arithmetic.

The interval guards prove scalar inequalities. These extra finite tests check
the translation of the matrix algebra and the water-level formula.
"""
from fractions import Fraction as F
from random import Random
from audit_precision import (bil,diag,eye,had,inverse,main_diag,mul,plus,
                             positive,scale,tr,vec)
from audit_slice_precision import pair,trace,norm2,binary_samples
import guard_contrast as guards
import guard_water_onset as onset


def jets(S):
    # Coefficients through order two of J(S+h) from a truncated series.
    def conv(a,b):
        return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(3)]
    u=1/S
    t=[F(7,10)-u,u*u,-u**3]
    v=conv(t,t)
    w=[f-3*g/4 for f,g in zip(v,t)]
    w[0]+=F(1,2)
    j,jp,j2=[F(14,15)*x for x in conv(v,w)]
    assert j==guards.j(u)
    assert jp==guards.c(t[0])*u**2
    assert -j2==(guards.c(t[0])-guards.deriv(t[0])*u/2)*u**3
    return j,jp,j2


def matrices():
    rng=Random(3422)
    legs=tests=inside=0
    for m,n in [(9,3),(11,4),(13,5),(15,5),(12,3),(14,4),(16,5),(18,5)]:
        p,V,D,G=binary_samples(m,n,m+1000)
        s=main_diag(V)
        T=sum(D)
        S=sum(s)
        j,jp,j2=jets(S)
        Z=scale(G,1/j)
        assert not any(vec(Z,D))
        # The D-centered representative need not have sup norm <=1.
        # Test the actual oscillation. Retain outside examples for algebra only.
        diameter2=max(Z[i][i]+Z[l][l]-2*Z[i][l] for i in range(m) for l in range(m))
        inside+=int(diameter2<=4)
        # Work directly with Z=zz' so no square roots are taken.
        R=sum(x*y for x,y in zip(D,main_diag(Z)))
        q=1/(1+j*R)
        A=diag(D)
        C=plus([[1/T]*m for _ in D],Z,j*q)
        assert V==plus(A,mul(A,C,A),-1)
        assert mul(V,Z,V)==scale(mul(A,Z,A),q*q)
        X=diag([1/x for x in D])
        prec=plus(X,G)
        assert mul(V,prec,V)==V
        for i in range(m):
            r=1-s[i]/D[i]
            tau=T-D[i]
            Rm=R-Z[i][i]*D[i]*T/tau
            assert r/s[i]==1/tau+j*Z[i][i]*(T/tau)**2/(1+j*Rm)
            legs+=1
        M=had(V,V)
        P=diag([2*y/x-1 for x,y in zip(D,s)])
        assert M==plus(mul(A,P,A),mul(A,A,had(C,C),A,A))
        assert trace(mul(V,X,V))<=S and sum(a*(1-2*b)**2 for a,b in zip(D,p))<=S
        Mi=inverse(M)
        W=[[F(rng.randint(-3,3)) for _ in D]for _ in D]
        W=plus(W,tr(W))
        W=plus(W,diag(vec(Mi,main_diag(mul(V,W,V)))),-1)
        R0=mul(V,W,V)
        assert not any(main_diag(R0))
        if trace(mul(R0,Z))<0:
            W=scale(W,-1)
            R0=scale(R0,-1)
        positive(plus(M,eye(m),F(-1,10**6)))
        for _ in range(2):
            w=[F(rng.randrange(-10,11),11)for _ in p]
            v=vec(V,w)
            s1=[(1-2*y)*x for x,y in zip(v,p)]
            delta=sum(s1)
            g=vec(Mi,[-a-jp*delta*b for a,b in zip(s1,main_diag(mul(V,Z,V)))])
            Y=plus(diag(g),Z,jp*delta)
            V1=scale(mul(V,Y,V),-1)
            assert main_diag(V1)==s1
            curv=2*j2*delta**2-2*jp*norm2(v)
            free=plus(mul(V,Y,V,Y,V),mul(V,Z,V),-curv/2)
            g2=vec(Mi,[2*(x+t*t) for x,t in zip(main_diag(free),v)])
            V2=plus(scale(free,2),mul(V,diag(g2),V),-1)
            assert main_diag(V2)==[-2*t*t for t in v]
            projector=plus(eye(m),[[F(1,m)]*m for _ in p],-1)
            orth=plus(plus(mul(prec,V2),mul(Y,V1),2),mul(plus(diag(g2),Z,curv),V))
            assert not any(map(any,mul(projector,orth)))
            computed=bil(W,v)+trace(mul(W,V2))/2
            rhs=bil(R0,w)+trace(mul(R0,Y,V,Y))-curv*trace(mul(R0,Z))/2
            assert computed==rhs
            assert trace(mul(R0,diag(g),V,Z))==q*trace(mul(R0,diag(g),A,Z))
            assert trace(mul(R0,Z,V,Z))==q*R*trace(mul(R0,Z))
            tests+=1
    assert inside>=7
    print('PASS restricted diagonal reciprocal identities',legs,
          'directional derivative and trace identities',tests,
          'matrices meeting the range hypothesis',inside,'of',tests//2)


def water():
    count=points=actual=0
    for h in [4,5,7,13,31,54,100,501,10000]:
        n=F(h*h)
        x=F(1,h)
        m=n*(h+3)/2+F(12*h,5)+2+20*x
        theta=n/m
        b=(m-n)/(m-1)
        eta=1-b
        u=1-b/n
        a=1-2*theta
        B=n*eta**2/(4*b*a)
        r=onset.coef(x)
        D=1+3*x+r*x*x
        Q=(D-2*x)*(D-4*x)
        assert D==2*m*x**3
        assert (1-B)/x**2==(2*r+1+(r*r-1)*x*x-2*x*Q/D)/((1-2*x**3/D)*Q)
        j,_,_=jets(b*n-1)
        assert eta**2/(4*b*b*a*a*j*x*x)==(1-x*x)**2*D**2/(Q*Q*j)
        for i in range(1,25):
            y=F(i,25)
            s=eta*y/a
            t=s/(u+2*s)
            tau=(eta+s)/(u+2*s)
            for v in [tau*k/23 for k in range(24)]+[t,theta,2*tau,n]:
                g=(eta-u*v)/(1-2*v) if v<=tau else -s
                f=v*(g+s)
                assert f*(g-(eta-a*s))<=-a*theta*s*(f-theta*s)/(theta-t)
                if v<=tau:
                    assert f-theta*s==(theta-v)*(u*v/(1-2*v)-s)
                points+=1
            assert n*s*(eta-a*s)/b==B*(1-4*(y-F(1,2))**2)
            assert B*4*y*(1-y)+(eta+s)**2/(4*b*b*j)<1
            count+=1
        # Integer m and a real water solution computed from an actual profile.
        m=(m.numerator+m.denominator-1)//m.denominator
        b=(m-n)/(m-1)
        eta=1-b
        u=1-b/n
        theta=n/m
        a=1-2*theta
        for mult in [1,2,3,4]:
            for v in range(1,20):
                t=theta*v/20
                g=(eta-u*t)/(1-2*t)
                T=t*(m-mult)
                A=n-T
                sig=T*g/A
                assert A/mult>(eta+sig)/(u+2*sig)
                t0=sig/(u+2*sig)
                lhs=(T*g*g+A*sig*sig)/b
                assert lhs<=n*sig*(eta-a*sig)/b-a*theta*sig**2*(n-(m-mult)*theta)/(b*(theta-t0))
                actual+=1
    print('PASS water tangents',points,'onset substitutions',count,
          'profiles with 1..4 upper labels',actual)


if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run without -O")
    guards.verify()
    onset.check()
    water()
    matrices()
    print('PASS. These tests cover the indicated formulas and interval bounds.')
