"""Rational second-order jets for the positive covariance perturbation."""
from fractions import Fraction as F
from random import Random

from universal_geom_audit import dot, matvec, sandwich, solve


class Jet:
    """Coefficients of a truncated polynomial in the perturbation parameter."""
    def __init__(self,a,b=0,c=0):
        self.x = (F(a),F(b),F(c))

    def __add__(self,t):
        y = jet(t)
        return Jet(*(a+b for a,b in zip(self.x,y.x)))

    __radd__ = __add__

    def __neg__(self):
        return Jet(*(-u for u in self.x))

    def __sub__(self,t):
        return self+(-jet(t))

    def __rsub__(self,t):
        return -self+jet(t)

    def __mul__(self,t):
        a,b,c = self.x
        u,v,w = jet(t).x
        return Jet(a*u,a*v+b*u,a*w+b*v+c*u)

    __rmul__ = __mul__

    def __truediv__(self,t):
        a,b,c = self.x
        u,v,w = jet(t).x
        x = a/u
        y = (b-x*v)/u
        return Jet(x,y,(c-x*w-y*v)/u)

    def __rtruediv__(self,t):
        return jet(t)/self


def jet(t):
    return t if isinstance(t,Jet) else Jet(t)


def covariance(X,z):
    D = [1/u for u in X]
    T = sum(D)
    a = 1-F(5,4)/T
    j = F(16,5)*a*a*a*a*a/T
    mean = dot(D,z)/T
    y = [x-mean for x in z]
    beta = 1/(1-j*dot(D,[u*u for u in y]))
    I = range(len(D))
    return [[F(i==k)*D[i]-D[i]*D[k]/T+j*beta*D[i]*D[k]*y[i]*y[k]
             for k in I] for i in I]


def check_case(n,case):
    rng = Random(27001*n+case)
    I = range(n)
    D = [F(rng.randint(33,48),100) for i in I]
    z = [F(0),F(1)]+[F(rng.randint(0,10),10) for i in range(n-2)]
    T = sum(D)
    assert T>F(5,4)
    Z = [u-dot(z,D)/T for u in z]
    x = F(5,4)/T
    c = F(16,5)*(1-x)**5
    h = F(16,5)*(1-x)**4*(1-6*x)
    eta = F(16,5)*(1-x)**3*(1-12*x+21*x*x)
    w = dot(D,[a*a for a in Z])/T
    beta = 1/(1-c*w)
    Q = [[F(0)]*n for i in I]
    for i in I:
        for k in range(i):
            Q[i][k]=Q[k][i]=F(rng.randint(-5,5))
    V = covariance([1/x for x in D],z)
    assert all(sum(row)==0 for row in V)
    Vz = matvec(V,z)
    assert Vz == [beta*D[i]*Z[i] for i in I]
    R = sandwich(V,Q)
    zRz = dot(z,matvec(R,z))
    coeff = [[V[i][k]**2-h*D[i]**2*Vz[k]**2/T**2 for k in I] for i in I]
    rhs = [h*D[i]**2*zRz/T**2-R[i][i] for i in I]
    corr = solve(coeff,rhs)
    for i in I:
        Q[i][i]+=corr[i]
    R = sandwich(V,Q)
    zRz = dot(z,matvec(R,z))
    assert all(R[i][i]==h*D[i]**2*zRz/T**2 for i in I)
    for _ in range(3):
        u = [F(rng.randint(-7,8),rng.randint(1,5)) for i in I]
        J = covariance([Jet(1/d,a) for d,a in zip(D,u)],z)
        dx = [d*a for d,a in zip(D,u)]
        alpha = dot(D,dx)/T
        v = [e*(r-h*alpha/c) for e,r in zip(Z,dx)]
        # Solving for the diagonal correction uses the transpose Jacobian.
        first = matvec(list(zip(*coeff)),u)
        for i in I:
            assert J[i][i].x[1]==-first[i]
            for k in I:
                assert J[i][k].x[0]==V[i][k]
        direct = sum((J[i][k]*Q[i][k] for i in I for k in I),Jet(0))
        predicted = (-dot(dx,matvec(R,dx))+c*beta*dot(v,matvec(R,v))+
                     (eta-h*h/c)*alpha*alpha*zRz)/T
        assert direct.x[1]==0 and direct.x[2]==predicted
    return 3,int(h>0),int(zRz<0)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Do not use -O')
    cases = [check_case(n,i) for n in (4,5,6,7,8,9,10,20,22) for i in range(3)]
    directions,positive_h,negative_g = map(sum,zip(*cases))
    assert 0 < positive_h < len(cases) and 0 < negative_g < len(cases)
    print('PASS rational second-order jets',len(cases),'matrices',directions,
          'directions, positive h',positive_h,'negative g',negative_g)
