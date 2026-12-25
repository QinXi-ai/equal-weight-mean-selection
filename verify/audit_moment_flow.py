"""Rational checks for moment flow and the signed fixed-size local argument."""
from fractions import Fraction as F
from itertools import combinations
from random import Random
from audit_fixed_size import dot,mat,diagonal_free


def form(Q,x):
    return dot(x,mat(Q,x))


def quad(m, rng):
    Q=[[F(0)]*m for _ in range(m)]
    for i,j in combinations(range(m),2):
        Q[i][j]=Q[j][i]=F(rng.randrange(-200,201),31)
    return Q


def curve(A,g,y):
    # x=p+a, so a(A+g-2x) = x(g-x).
    a=y*(g-y)/(A+g-2*y)
    p=y-a
    t=A-2*a
    assert a*(A-a)==p*(g-p) and t>0
    return p,a,t,(g-2*p)/t


def flow():
    rng=Random(761)
    count=turns=0
    for m in range(3,13):
        for _ in range(15):
            A=F(rng.randrange(52,90),100)
            g=F(rng.randrange(23,51),100)
            p,a,t,D=map(list,zip(*(curve(A,g,(A+g)*F(rng.randrange(1,42),100))for _ in range(m))))
            Q=quad(m,rng)
            w=[2*l/q for l,q in zip(mat(Q,a),t)]
            W=[[Q[i][j]+(i==j)*w[i]for j in range(m)]for i in range(m)]
            assert mat(W,a)==[A*h/2 for h in w]
            r=[F(rng.randrange(-10,11))for _ in range(m)]
            ap=[c*h for c,h in zip(D,r)]
            app=[-2*(1-h*h)*v*v/s for h,v,s in zip(D,r,t)]
            assert max(map(abs,D))<1
            assert form(W,r)-form(W,ap)==form(Q,r)-form(Q,ap)-dot(app,mat(Q,a))
            count+=1
            for _ in range(3):
                u,v,z=(F(rng.randrange(-10,11),9)for _ in range(3))
                dg=u*g-v*A
                dA=A*(u-z)/2
                da=[(i*dg-j*dA)/b for i,j,b in zip(p,a,t)]
                raw=-u*(form(Q,p)-form(Q,a))-2*dot(mat(Q,a),da)
                assert raw==-u*form(W,p)+2*v*dot(mat(W,p),a)-z*form(W,a)
                turns+=1
            q=p[0];c=a[0]/A;den=q*q-c*c*A*A
            assert den>0 and c<F(1,2)
            assert g==q+c*(1-c)*A*A/q
            u,v,z=c*c*A*A/den,c*A*q/den,q*q/den
            assert u*z==v*v and u*q==v*a[0] and v*q==z*a[0]
            assert A*(u-z)/2==-A/2 and u*g-v*A==-c*(1-c)*A*A/q
    print('PASS transfer Hessian, parameter direction, endpoint barrier',count,turns,flush=True)


def signed():
    rng=Random(1213)
    count=unstable=0
    for k in range(3,8):
        for m in range(2*k+1,5*k):
            for i in range(2,m):
                x=F(1,6);y=(k-i*x)/(m-i)
                if not x<y<F(1,2):continue
                S=(i*x/(1-2*x)+(m-i)*y/(1-2*y))/k
                A=k*(1+S)/(1+(2*k-1)*S)
                alpha=1+A/k;g=alpha-A
                data=[curve(A,g,alpha*v)for v in (x,y)]
                if data[1][0]>=1 or data[1][1]>=0:continue
                p,a,t,D=map(list,zip(*(data[:1]*i+data[1:]*(m-i))))
                assert sum(p)==k and sum(a)==A and A>g and min(t)>0
                lam=(k-1)/(k-g)
                assert lam==1/alpha
                for j in (0,-1):
                    assert lam*(p[j]*(k-p[j])-a[j]*(A-a[j]))==(k-1)*p[j]
                u=[c/b for c,b in zip(a,t)]
                h=1+sum(u)
                z=[(u0+c/A)/h for u0,c in zip(u,a)]
                assert h>=2 and sum(z)==1 and z[0]>0>z[-1]
                assert all(h*s-2*c/A==2*c*c/(A*b)for s,c,b in zip(z,a,t))
                xi=i*z[0]*D[-1]+(m-i)*z[-1]*D[0]
                assert xi<D[-1] and all(abs(s)<1 for s in D)
                l=[1/(s-xi)for s in D]
                assert dot(l,z)==0 and dot(l,a)<0
                assert (xi<-1)==(sum(j/(1+d) for j,d in zip(z,D))<0)
                if xi<-1:unstable+=1
                if count<15 or count%29==0:
                    r=[F(rng.randrange(-5,6))for _ in range(m-1)]
                    r.append(-sum(r))
                    dr=[b*c for b,c in zip(r,D)]
                    B=[v-v0*sum(dr)for v,v0 in zip(dr,z)]
                    assert dot(l,B)==xi*dot(l,r)
                    Q=quad(m,rng)
                    gauge,G=diagonal_free(A,a,Q)
                    def level(p,a,k,lam,Q):
                        return lam*(form(Q,p)-form(Q,a))
                    assert level(p,a,k,lam,G)-level(p,a,k,lam,Q)==2*(k-1)*dot(gauge,p)
                    dA=dot(D,r)/h
                    J=[v-r0*dA for v,r0 in zip(dr,u)]
                    assert sum(J)==dA and form(G,J)==form(G,B)
                    # Vary gamma at fixed p, including the response of A.
                    dA=sum(v/b for v,b in zip(p,t))/h
                    dg=[(v-c*dA)/b for v,c,b in zip(p,a,t)]
                    assert sum(dg)==dA
                    assert (lam/(k-g)*(form(G,p)-form(G,a))-2*lam*dot(mat(G,a),dg)
                            ==lam/(k-g)*form(G,p))
                count+=1
    assert count>unstable>0
    print('PASS signed slice gauge, spectral sign, exceptional mode and gamma derivative',
          count,'exceptional roots below -1',unstable,flush=True)


def tests():
    if not __debug__:raise RuntimeError('Run without -O')
    flow()
    signed()


if __name__=='__main__':tests()
