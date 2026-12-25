"""Rational covariance differentiation with two opposite inverse signs."""
from fractions import Fraction as F
from random import Random
from universal_geom_adaptive_audit import dot, matvec, solve, sandwich, Jet, fourth
from universal_geom_pair import CASES


def direct_covariance(X,z,y,params,root,K):
    a,B,C,P,cap,_,T0=params
    D=[1/t for t in X]
    T=sum(D)
    center=dot(D,z)/T
    var=dot(D,[(t-center)*(t-center) for t in z])/T
    j=1/(a+B*fourth(1/T,root)/T+C*center*center+P*var)
    f=cap/K*(1-T0/T)
    ix=range(len(z))
    V=[[F(i==k)*D[i]-D[i]*D[k]/T for k in ix] for i in ix]
    # Reverse the two low-rank operations from the analytic proof.
    for direction,weight in ((y,-f),(z,j)):
        vector=matvec(V,direction)
        coeff=weight/(1+weight*dot(direction,vector))
        V=[[V[i][k]-coeff*vector[i]*vector[k] for k in ix] for i in ix]
    return V


def audit(params,root,n,seed):
    a,B,C,P,cap,K0,T0=params
    u=root**4
    T=1/u
    K=max(n,K0)
    rng=Random(113*n+seed)
    ix=range(n)
    D=[rng.randint(90,110) for _ in ix]
    D=[t*T/sum(D) for t in D]
    assert max(D)<=F(1,2) and T>T0
    z=[F(-1),F(1)]+[F(rng.randint(-8,8),9) for _ in range(n-2)]
    y=[F(rng.randint(0,9),9) for _ in ix]
    theta=dot(D,z)/T
    Z=[x-theta for x in z]
    Y=[x-dot(D,y)/T for x in y]
    v=dot(D,[x*x for x in z])/T
    W=[x*x-v for x in z]
    w=v-theta*theta
    sigma=T*w
    phi=B*root*u
    A=F(5,4)*phi
    A2=F(9,8)*A
    j=1/(a+phi+P*v+(C-P)*theta*theta)
    q=1/(1+j*sigma)
    chi=cap*(T-T0)/K
    h=T0*cap/K
    d=j*q*dot(D,[x*t for x,t in zip(Z,Y)])
    Ys=[t-d*x for t,x in zip(Y,Z)]
    wy=dot(D,[x*t for x,t in zip(Y,Ys)])/T
    b=1/(1-chi*wy)
    V=[[F(i==k)*D[i]-D[i]*D[k]*(u+j*q*Z[i]*Z[k]-u*chi*b*Ys[i]*Ys[k])
        for k in ix] for i in ix]
    vz,vy=matvec(V,z),matvec(V,y)
    Q=[[F(0)]*n for i in ix]
    for i in ix:
        for k in range(i):
            Q[i][k]=Q[k][i]=F(rng.randint(-5,5))
    R=sandwich(V,Q)
    Gz=dot(z,matvec(R,z))
    Gy=dot(y,matvec(R,y))
    fz=[j*j*D[i]**2*u*(A-2*(C-P)*theta*Z[i]-P*W[i]) for i in ix]
    fy=[-h*D[i]**2*u*u for i in ix]
    mat=[[V[i][k]**2-fz[i]*vz[k]**2-fy[i]*vy[k]**2 for k in ix] for i in ix]
    diag=solve(mat,[fz[i]*Gz+fy[i]*Gy-R[i][i] for i in ix])
    for i in ix:
        Q[i][i]+=diag[i]
    R=sandwich(V,Q)
    Gz=dot(z,matvec(R,z))
    Gy=dot(y,matvec(R,y))
    assert all(R[i][i]==fz[i]*Gz+fy[i]*Gy for i in ix)
    assert sum(R[i][i]/D[i] for i in ix)==j*j*Gz*A-h*Gy/T
    for _ in range(3):
        step=[F(rng.randint(-5,5),rng.randint(1,7)) for _ in ix]
        cov=direct_covariance([Jet(1/t,s) for t,s in zip(D,step)],z,y,params,root,K)
        diag_deriv=matvec(list(zip(*mat)),step)
        assert all(cov[i][i].x[1]==-diag_deriv[i] for i in ix)
        assert all(cov[i][k].x[0]==V[i][k] for i in ix for k in ix)
        raw=sum((cov[i][k]*Q[i][k] for i in ix for k in ix),Jet(0))
        x=[D[i]*step[i] for i in ix]
        wx=[D[i]*x[i]/T for i in ix]
        alpha,gamma,xi=sum(wx),dot(wx,Z),dot(wx,W)
        deriv=A*alpha-2*(C-P)*theta*gamma-P*xi
        Jz=[t*(s+j*deriv) for t,s in zip(Z,x)]
        Jy=[Y[i]*x[i]-d*Jz[i] for i in ix]
        second=-u*dot(x,matvec(R,x))-j*q*dot(Jz,matvec(R,Jz))
        second+=j*j*Gz*(alpha*deriv+(A2-A)*alpha*alpha+(C-P)*gamma**2)
        second+=u*(chi*b*dot(Jy,matvec(R,Jy))+2*h*b*alpha*dot(Y,matvec(R,Jy))
                   +(h*h*b*wy-h)*alpha*alpha*Gy)
        assert raw.x[1]==0 and raw.x[2]==second
    return 3,int(Gz>0),int(Gy<0)


if __name__=='__main__':
    import sys
    if not __debug__:
        raise RuntimeError('Do not use -O')
    for name in sys.argv[1:] or CASES:
        data=[audit(CASES[name],root,n,seed) for seed in range(3)
              for root,n in [(F(2,3),14),(F(5,8),17),(F(3,5),20)]]
        print(name,'matrices',len(data),'directions',sum(v[0] for v in data),
              'positive z',sum(v[1] for v in data),'negative y',sum(v[2] for v in data),flush=True)
    print('PASS')
