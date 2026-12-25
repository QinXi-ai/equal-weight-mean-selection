"""Independent rational second-order differentiation of the mixed inverse.

No derivatives of the inverse formula are fed into covariance().
"""
from fractions import Fraction as F
from random import Random
from sys import argv

from universal_geom_audit import dot, matvec, solve
from universal_geom_positive_audit import Jet
from universal_geom_mixed_guard import CASES, P_VALUES


def covariance(X,z,y,params,K,P):
    a,B,C,L,cap,_ = params
    D = [1/x for x in X]
    T = sum(D)
    theta = dot(D,z)/T
    Z = [x-theta for x in z]
    sigma = dot(D,[x*x for x in Z])
    j = 1/(a+B/T+C*theta*theta+(L+P/T)*sigma)
    f = cap/K*(1-5/T)
    I = range(len(X))
    V = [[F(i==k)*D[i]-D[i]*D[k]/T for k in I] for i in I]
    # Apply the rank corrections in the opposite order from the proof.
    for v,t in [(y,-f),(z,j)]:
        h = matvec(V,v)
        c = t/(1+t*dot(v,h))
        V = [[V[i][k]-c*h[i]*h[k] for k in I] for i in I]
    return V


def sandwich(V,Q):
    P = [matvec(Q,row) for row in V]
    return [[dot(v,q) for q in P] for v in V]


def test(name,n,case):
    params = CASES[name]
    P = P_VALUES.get(name,F(0))
    a,B,C,L,cap,K0 = params
    I = range(n)
    rng = Random(1902*n+case+ord(name))
    D = [F(rng.randint(37,47),100) for i in I]
    z = [F(rng.randint(-9,7)+case,11) for i in I]
    y = [F(rng.randint(0,10),10) for i in I]
    T = sum(D)
    K = max(n,K0)
    assert T>5 and max(map(abs,z))<=1
    theta = dot(D,z)/T
    Z = [x-theta for x in z]
    Y = [x-dot(D,y)/T for x in y]
    sigma = dot(D,[x*x for x in Z])
    j = 1/(a+B/T+C*theta**2+(L+P/T)*sigma)
    q = 1/(1+j*sigma)
    chi = cap*(T-5)/K
    h = 5*cap/K
    d = j*q*dot(D,[x*u for x,u in zip(Z,Y)])
    Ys = [t-d*x for t,x in zip(Y,Z)]
    wy = dot(D,[x*u for x,u in zip(Y,Ys)])/T
    b = 1/(1-chi*wy)
    V = covariance([1/x for x in D],z,y,params,K,P)
    vz,vy = matvec(V,z),matvec(V,y)
    assert all(sum(row)==0 for row in V)
    assert vy==[b*t*u for t,u in zip(D,Ys)]
    for i in I:
        for k in I:
            assert V[i][k] == (F(i==k)*D[i]-D[i]*D[k]*(
                1/T+j*q*Z[i]*Z[k]-chi*b*Ys[i]*Ys[k]/T))
    Q = [[F(0)]*n for i in I]
    for i in I:
        for k in range(i):
            Q[i][k]=Q[k][i]=F(rng.randint(-4,5))
    R = sandwich(V,Q)
    Gz = dot(z,matvec(R,z))
    Gy = dot(y,matvec(R,y))
    Fz = [j*j*D[i]**2*((B+P*sigma)/T**2-2*C*theta*Z[i]/T-(L+P/T)*Z[i]**2) for i in I]
    Fy = [-h*D[i]**2/T**2 for i in I]
    coeff = [[V[i][k]**2-Fz[i]*vz[k]**2-Fy[i]*vy[k]**2 for k in I] for i in I]
    rhs = [Fz[i]*Gz+Fy[i]*Gy-R[i][i] for i in I]
    correction = solve(coeff,rhs)
    for i in I:
        Q[i][i]+=correction[i]
    R = sandwich(V,Q)
    Gz = dot(z,matvec(R,z))
    Gy = dot(y,matvec(R,y))
    assert all(R[i][i]==Fz[i]*Gz+Fy[i]*Gy for i in I)
    assert sum(R[i][i]/D[i] for i in I)==j*j*Gz*(B/T-L*sigma)-h*Gy/T
    for _ in range(2):
        dx = [F(rng.randint(-7,8),rng.randint(1,5)) for i in I]
        J = covariance([Jet(1/t,u) for t,u in zip(D,dx)],z,y,params,K,P)
        x = [t*u for t,u in zip(D,dx)]
        alpha = dot(D,x)/T
        gamma = dot(D,[v*w for v,w in zip(x,Z)])/T
        beta_sigma = dot(D,[v*w*w for v,w in zip(x,Z)])
        df = (B+P*sigma)*alpha/T-2*C*theta*gamma-(L+P/T)*beta_sigma
        Vz = [t*(u+j*df) for t,u in zip(Z,x)]
        Vy = [Y[i]*x[i]-d*Vz[i] for i in I]
        first = matvec(list(zip(*coeff)),dx)
        for i in I:
            assert J[i][i].x[1]==-first[i]
            assert all(J[i][k].x[0]==V[i][k] for k in I)
        direct = sum((J[i][k]*Q[i][k] for i in I for k in I),Jet(0))
        predicted = -dot(x,matvec(R,x))/T-j*q*dot(Vz,matvec(R,Vz))
        predicted += j*j*Gz*((B+P*sigma)*alpha*alpha/T-2*C*theta*alpha*gamma
                              +(C-L*T-P)*gamma*gamma-P*alpha*beta_sigma/T)
        predicted += (chi*b*dot(Vy,matvec(R,Vy))+2*h*b*alpha*dot(Y,matvec(R,Vy))
                      +(h*h*b*wy-h)*alpha*alpha*Gy)/T
        assert direct.x[1]==0 and direct.x[2]==predicted
    return 2, int(Gz>0), int(Gy<0)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Do not use -O')
    for name in argv[1:] or CASES:
        rows = [test(name,n,i) for n,i in [(14,1),(15,0),(17,2),(21,3)]]
        directions,gz,gy = map(sum,zip(*rows))
        print('PASS mixed jets',name,len(rows),'matrices',directions,
              'directions, positive projected z',gz,'negative projected y',gy,flush=True)
