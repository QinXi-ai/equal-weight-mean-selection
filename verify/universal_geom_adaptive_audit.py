"""Differentiate the covariance directly for the two single-direction theorems.

All entries in these tests are rational. A fourth root of the T parameter
is fixed only at the expansion point, then lifted by polynomial identity.
"""
from fractions import Fraction as F
from random import Random
from universal_geom_mixed_audit import dot, matvec, solve, sandwich, Jet
from universal_geom_adaptive import PARAMS


def fourth(x,root):
    a,b,c = x.x
    assert a==root**4
    first = b/(4*root**3)
    second = (c-6*root*root*first*first)/(4*root**3)
    y = Jet(root,first,second)
    assert (y*y*y*y).x==x.x
    return y


def direct_covariance(X,z,params,root):
    a,b,c,p,d,r = params
    D = [1/t for t in X]
    T = sum(D)
    center = dot(D,z)/T
    second = dot(D,[t*t for t in z])/T
    upower = (1/T if r==1 else fourth(1/T,root)/T)
    j = 1/(a+b*upower+p*second+(c-p)*center*center/(1+d*second))
    # Work by a rank-one update of the unperturbed fixed-size covariance.
    ix = range(len(z))
    P = [[F(i==k)*D[i]-D[i]*D[k]/T for k in ix] for i in ix]
    u = matvec(P,z)
    kappa = j/(1+j*dot(z,u))
    return [[P[i][k]-kappa*u[i]*u[k] for k in ix] for i in ix]


def audit(params,root,n,seed):
    a,b,c,p,d,r = params
    u = root**4
    T = 1/u
    rng = Random(131*n+seed)
    ix = range(n)
    D = [rng.randint(90,110) for _ in ix]
    D = [t*T/sum(D) for t in D]
    assert max(D)<=F(1,2)
    z = [F(-1),F(1)]+[F(rng.randint(-8,8),9) for _ in range(n-2)]
    theta = dot(D,z)/T
    Z = [x-theta for x in z]
    v = dot(D,[x*x for x in z])/T
    W = [x*x-v for x in z]
    w = v-theta*theta
    assert w == dot(D,[x*x for x in Z])/T
    sigma = T*w
    C = (c-p)/(1+d*v)
    dt = d*theta/(1+d*v)
    pp = p-C*theta*dt
    assert 0<pp<=p
    phi = b*u*(root if r!=1 else F(1))
    A,A2 = r*phi,r*(r+1)*phi/2
    j = 1/(a+phi+p*v+C*theta*theta)
    q = 1/(1+j*sigma)
    V = [[F(i==k)*D[i]-D[i]*D[k]*(u+j*q*Z[i]*Z[k]) for k in ix] for i in ix]
    vz = matvec(V,z)
    Q = [[F(0)]*n for i in ix]
    for i in ix:
        for k in range(i):
            Q[i][k] = Q[k][i] = F(rng.randint(-5,5))
    R = sandwich(V,Q)
    Gz = dot(z,matvec(R,z))
    fz = [j*j*D[i]**2*u*(A-2*C*theta*Z[i]-pp*W[i]) for i in ix]
    mat = [[V[i][k]**2-fz[i]*vz[k]**2 for k in ix] for i in ix]
    diag = solve(mat,[fz[i]*Gz-R[i][i] for i in ix])
    for i in ix:
        Q[i][i] += diag[i]
    R = sandwich(V,Q)
    Gz = dot(z,matvec(R,z))
    assert all(R[i][i]==fz[i]*Gz for i in ix)
    assert sum(R[i][i]/D[i] for i in ix) == j*j*Gz*A
    for _ in range(3):
        step = [F(rng.randint(-5,5),rng.randint(1,7)) for _ in ix]
        cov = direct_covariance([Jet(1/t,s) for t,s in zip(D,step)],z,params,root)
        diag_deriv = matvec(list(zip(*mat)),step)
        assert all(cov[i][i].x[1]==-diag_deriv[i] for i in ix)
        assert all(cov[i][k].x[0]==V[i][k] for i in ix for k in ix)
        raw = sum((cov[i][k]*Q[i][k] for i in ix for k in ix),Jet(0))
        x = [D[i]*step[i] for i in ix]
        wx = [D[i]*x[i]/T for i in ix]
        alpha,gamma,xi = sum(wx),dot(wx,Z),dot(wx,W)
        deriv = A*alpha-2*C*theta*gamma-pp*xi
        transformed = [t*(s+j*deriv) for t,s in zip(Z,x)]
        second = -u*dot(x,matvec(R,x))-j*q*dot(transformed,matvec(R,transformed))
        second += j*j*Gz*(alpha*deriv+(A2-A)*alpha*alpha+C*(gamma-dt*xi)**2)
        assert raw.x[1]==0 and raw.x[2]==second
    return 3,int(Gz>0)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Do not use -O')
    for name,par in [('centered',(F(7,5),F(7),F(9,2),F(9,5),F(0),F(1))),
                     ('adaptive',(*PARAMS[:5],F(5,4)))]:
        data = [audit(par,root,n,seed) for seed in range(3)
                for root,n in [(F(3,4),9),(F(5,7),11),(F(2,3),14)]]
        print(name,'matrices',len(data),'directions',sum(v[0] for v in data),
              'positive projections',sum(v[1] for v in data),flush=True)
    print('PASS')
