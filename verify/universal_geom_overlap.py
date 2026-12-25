"""Exact checks for the two overlapping profiles in UNIVERSAL_GEOMETRY_ZH.md.

Checks are in rational arithmetic.  No numerical optimizer or tolerance is used.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from random import Random

from universal_geom_audit import dot, sandwich, solve


def covariance(z, w, r, t, v):
    I = range(len(z))
    return [[(r*z[i]+t*w[i])*F(i == j) - r*z[i]*z[j] - t*w[i]*w[j]
             + v*(z[i]-w[i])*(z[j]-w[j]) for j in I] for i in I]


def rational_point(n, seed, frozen, paired):
    """Use v=1/4, t=1/2 and a rational parametrization of the discriminant."""
    rng = Random(seed)
    for _ in range(100):
        k = 2 if paired else 1
        a = [0]*frozen+[rng.randint(20,40) for i in range(n-frozen)]
        b = [rng.randint(20,40) for i in range(n)]
        z = [F(x,k*sum(a)) for x in a]*k
        w0 = [F(x,k*sum(b)) for x in b]*k
        if max(x+y for x,y in zip(z,w0)) >= F(9,10):
            continue
        scale = F(rng.randint(1,3),50)
        q = [scale*x*(1-x)/(1-x-y) for x,y in zip(z,w0)]
        c = (sum(1-x-y for x,y in zip(z,w0) if x)-sum(q)/2) / (
            2*sum(x*(1-x)/a for x,a in zip(z,q) if x))
        w = [1-x-a/2-2*c*x*(1-x)/a if x else y
             for x,y,a in zip(z,w0,q)]
        assert sum(w) == 1 and c > 0
        if min(w) <= 0:
            continue
        r, t, v = F(1,2)+c, F(1,2), F(1,4)
        if any(r*x+t*y > F(1,2) for x,y in zip(z,w)):
            continue
        p = [(x+y+a)/2 for x,y,a in zip(z,w,q)]
        if paired:
            p[n:] = [1-x for x in p[n:]]
            assert sum(p) == n
        else:
            p = [1-x if rng.randrange(2) else x for x in p]
        return z,w,p,r,t,v
    raise AssertionError('point generation')


def check_slice(z,w,p,r,t,v,c=F(0),d=F(0)):
    I = range(len(z))
    active = [i for i in I if z[i]]
    n = len(active)
    A = range(n)
    R, S = r-v-c, t-v-d
    assert sum(z) == sum(w) == 1
    V = covariance(z,w,r,t,v)
    if c:
        assert d > 0 and z[-1] == w[-1] == 0
        assert R > v*c/d and S >= v*d/c
        assert min(v+c+v*c/d,v+d+v*d/c) >= F(1,2)
        for i,j in product(I,repeat=2):
            V[i][j] += c*(z[i]-F(i==I[-1]))*(z[j]-F(j==I[-1]))
            V[i][j] += d*(w[i]-F(i==I[-1]))*(w[j]-F(j==I[-1]))
    else:
        assert R > v >= F(1,4) and S >= v
    assert all(sum(row) == 0 for row in V)
    assert all(0 <= r*z[i]+t*w[i] <= F(1,2) for i in I)
    assert all(p[i]*(1-p[i]) == V[i][i] for i in I)
    T = [r-2*R*z[i]-2*v*w[i] for i in active]
    f = [z[i]*(1-z[i]) for i in active]
    e = [1-2*p[i] for i in active]
    x = [z[i] for i in active]
    for k,i in enumerate(active):
        assert T[k] >= r-max(R/r,v/t) > 0
        assert T[k]**2/R-e[k]**2 == (r*r/R-1+4*(S-v*v/R)*w[i]*(1-w[i])
                                     +4*(d-v*c/R)*w[i]) > 0
        if R < v+c-2*v*w[i]:
            assert 2*(1-x[k])*T[k]-e[k]**2 == (
                2*r-1+2*(v+c-R-2*v*w[i])*x[k]+4*(S*(1-w[i])+d)*w[i]) > 0
    # Differentiate p_i(1-p_i) = V_ii and sum z_i=1 directly.
    jac = [[T[i]*F(i == j) for j in A]+[f[i]] for i in A]
    jac.append([F(1)]*n+[F(0)])
    J = list(zip(*[solve(jac,[e[i]*F(i == j) for i in A]+[F(0)]) for j in A]))
    pairs = list(combinations_with_replacement(A,2))

    def unpack(y):
        M = [[F(0)]*n for _ in A]
        for (i,j),a in zip(pairs,y):
            M[i][j] = M[j][i] = a
        return M,y[len(pairs):]

    def residual(y):
        M,pi = unpack(y)
        C = sandwich(J,M)
        return [M[i][j]-R*C[i][j]-sum(
                pi[k]*(F(i == k)-x[i])*(F(j == k)-x[j]) for k in A)
                for i,j in pairs]+[pi[i]+C[i][n] for i in A]

    m = len(pairs)+n
    columns = [residual([F(i == j) for i in range(m)]) for j in range(m)]
    rhs = [F(0)]*len(pairs)+x
    solution = solve(list(zip(*columns)),rhs)
    assert residual(solution) == rhs
    M,pi = unpack(solution)
    assert min(pi) > 0 and sum(pi) == 1
    assert all(sum(row) == 0 for row in M)
    minor = [row[:-1] for row in M[:-1]]
    while minor:
        assert minor[0][0] > 0
        minor = [[x-row[0]*y/minor[0][0] for x,y in zip(row[1:],minor[0][1:])]
                 for row in minor[1:]]
    C = sandwich(J,M)
    rhs = [R*C[i][i]-(1-2*x[i])*C[i][n]-M[i][i] for i in A]+[F(0)]
    dr = solve(jac,rhs)
    assert dr == [F(0)]*n+[F(-1)]
    # Check the raw second derivative also in rows with z_i=0, w_i>0.
    Z = [F(0)]*len(z)
    dRz = [F(0)]*len(z)
    dpp = [[F(0)]*len(z) for i in I]
    dzz = [[F(0)]*len(z) for i in I]
    for i,j in enumerate(active):
        Z[j] = dr[i]
        dRz[j] = C[i][n]
        for k,l in enumerate(active):
            dpp[j][l] = M[i][k]
            dzz[j][l] = C[i][k]
    for i,j in product(I,repeat=2):
        diag = F(i == j)
        s = dr[n]*(z[i]*diag-z[i]*z[j]) - R*dzz[i][j]
        s += R*(Z[i]*diag-z[i]*Z[j]-Z[i]*z[j])
        s += v*(Z[i]*diag-w[i]*Z[j]-Z[i]*w[j])
        s += c*(Z[i]*diag-F(i==I[-1])*Z[j]-Z[i]*F(j==I[-1]))
        s += dRz[i]*diag-z[i]*dRz[j]-dRz[i]*z[j]
        assert dpp[i][j]+s == 0
    return len(z)**2


def check_transform(m,seed):
    rng = Random(seed)
    I = range(m)
    for _ in range(200):
        u = [rng.randint(1,9) for i in I]
        h0 = [rng.randint(-8,8) for i in I]
        if max(h0) == min(h0):
            continue
        T = F(m,5)
        D = [T*x/sum(u) for x in u]
        if max(D)>F(1,2):
            continue
        h = [(x-dot(u,h0)/F(sum(u)))/F(12*m) for x in h0]
        assert dot(D,h) == 0
        mu,nu = max(h),-min(h)
        delta = mu+nu
        U = T*mu*nu
        v = U*(1-U)/delta**2
        r,t = T*nu/delta,T*mu/delta
        if v >= F(1,4) and min(r,t) >= 2*v:
            break
    else:
        raise AssertionError('transform generation')
    assert U-sum(d*x*x for d,x in zip(D,h)) == sum(d*(mu-x)*(x+nu) for d,x in zip(D,h))
    z = [d*(x+nu)/(r*delta) for d,x in zip(D,h)]
    w = [d*(mu-x)/(t*delta) for d,x in zip(D,h)]
    assert min(z) == min(w) == 0 and sum(z) == sum(w) == 1
    V = covariance(z,w,r,t,v)
    for i in I:
        assert r*z[i]+t*w[i] == D[i]
        assert U*(z[i]-w[i])/delta == D[i]*h[i]
        for j in I:
            assert V[i][j] == F(i == j)*D[i]-D[i]*D[j]*(1/T+h[i]*h[j])
    W = covariance(z,w,2*v,2*v,v)
    x = [(a+b)/2 for a,b in zip(z,w)]
    for i,j in product(I,repeat=2):
        assert W[i][j] == 4*v*(F(i == j)*x[i]-x[i]*x[j])
    return len(set(h))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Do not use -O')
    cases = terms = paired_cases = frozen_cases = 0
    for n,case in product(range(3,7),range(6)):
        paired = n == 3
        frozen = case % 2
        terms += check_slice(*rational_point(n,700*n+case,frozen,paired))
        cases += 1
        paired_cases += paired
        frozen_cases += frozen
    print('PASS overlap derivatives',cases,'raw entries',terms,
          'integer total',paired_cases,'with frozen rows',frozen_cases,flush=True)
    sizes = [check_transform(m,222*m+i) for m in range(6,21) for i in range(5)]
    assert max(sizes) >= 8
    print('PASS profile conversion and final collapse',len(sizes),'max distinct scores',max(sizes))
