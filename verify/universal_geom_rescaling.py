"""Exact checks of the rescaling and endpoint comparison in section 10."""
from fractions import Fraction as F
from random import Random
from universal_geom_audit import dot


def positive_definite(M):
    n = len(M)
    assert all(M[i][j]==M[j][i] for i in range(n) for j in range(i))
    while M:
        assert M[0][0]>0
        M = [[x-row[0]*y/M[0][0] for x,y in zip(row[1:],M[0][1:])]
             for row in M[1:]]


def test(n,seed):
    rng = Random(seed)
    I = range(n)
    D = [F(rng.randint(22,25),100) for i in I]
    T = sum(D)
    assert T>2
    for _ in range(100):
        z = [F(rng.randint(0,20),20) for i in I]
        theta = dot(D,z)/T
        a = [x-theta for x in z]
        sigma = dot(D,[x*x for x in a])
        R = sigma/(1+sigma)
        U = T*theta*(1-theta)/(1+sigma)
        if U>F(1,2) and R>0:
            break
    else:
        raise AssertionError('parameter generation')
    C = [[1/T+x*y/(1+sigma) for x in a] for y in a]
    tau = [C[i][i] for i in I]
    assert max(tau)<1-R
    Z = [d*t for d,t in zip(D,tau)]
    P = [1-2*x for x in Z]
    E2 = [1-4*D[i]*(1-Z[i]) for i in I]
    for i in I:
        assert P[i]**2-tau[i]*E2[i]==1-tau[i]
    # Work in the diagonal congruence by D^(1/2), so no radicals are used.
    V = [[F(i==j)*D[i]-D[i]*D[j]*C[i][j] for j in I] for i in I]
    N = [[V[i][j]**2/(D[j]**2) for j in I] for i in I]
    assert all(N[i][j]==F(i==j)*P[i]+D[i]**2*C[i][j]**2 for i in I for j in I)
    res = [[sum(N[i][k]*N[j][k]*D[k]/tau[k] for k in I)
            -F(i==j)*E2[i]*D[i] for j in I] for i in I]
    # D^(1/2) N_standard D^(-1/2) is the rational matrix N above.
    positive_definite(res)
    B = [[C[i][j]**2 for j in I] for i in I]
    positive_definite([[F(i==j)*4*(1-tau[i])*tau[i]/D[i]-B[i][j]
                        for j in I] for i in I])
    for i in I:
        for j in I:
            cross = (P[i]*Z[j]+Z[i]*P[j])*B[i][j]
            assert cross == (1-(1-4*Z[i])*(1-4*Z[j]))*B[i][j]/4
    assert 1+sum(d*t*t/(1-t) for d,t in zip(D,tau)) <= 2*T/(T-1)-R < 4
    return int(U>1),int(min(min(x) for x in C)<0)


def endpoint(T,d,y):
    if d>1-1/(2*T-1)**2:
        return 0
    U = T*d*y*(1-y)
    if U>=F(1,2) or 4*U*(1-U)>=d:
        return 0
    assert y*(1+2*T*d*(1-y)**2) <= 1-y
    return 1


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Do not use -O')
    cases = [test(n,6200*n+i) for n in (10,12,14,18,22,28) for i in range(6)]
    large,positive = map(sum,zip(*cases))
    assert min(large,positive)>0
    print('PASS exact congruences',len(cases),'U>1',large,'positive off-diagonal',positive)
    samples = sum(endpoint(F(t,4),F(d,25),F(y,40)) for t in range(5,82,2)
                  for d in range(1,25) for y in range(1,21))
    assert samples>0
    print('PASS endpoint extension cases',samples)
