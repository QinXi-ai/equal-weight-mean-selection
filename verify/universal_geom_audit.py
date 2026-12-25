"""Rational algebra checks for UNIVERSAL_GEOMETRY_ZH.md.

This checks the weighted slice, endpoint perturbations and explicit laws.
The separation and compactness arguments are mathematical parts of the proof.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from random import Random


def solve(a, b):
    rows = [list(row) + [rhs] for row, rhs in zip(a, b)]
    assert all(len(row) == len(rows) + 1 for row in rows)
    for i in range(len(rows)):
        k = next(j for j in range(i, len(rows)) if rows[j][i])
        rows[i], rows[k] = rows[k], rows[i]
        v = rows[i][i]
        rows[i] = [x / v for x in rows[i]]
        for j in range(len(rows)):
            t = rows[j][i]
            if j != i and t:
                rows[j] = [x - t * y for x, y in zip(rows[j], rows[i])]
    return [row[-1] for row in rows]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def matvec(M, v):
    return [dot(row, v) for row in M]


def sandwich(B, M):
    return [[dot(a, matvec(M, b)) for b in B] for a in B]


def rank(p, c):
    assert all(0 < x < 1 and 0 < y <= min(x, 1 - x) for x, y in zip(p, c))
    d = [x * (1 - x) + y*y for x, y in zip(p, c)]
    h = [y / z for y, z in zip(c, d)]
    return dot(c, h), max(h), h


def point(n, seed, force_top, a_star=F(1)):
    """Generate rational values directly on A=S+a_star^2/(4S)."""
    rng = Random(seed)
    for _ in range(5000):
        S = a_star * F(rng.randint(51, 83), 100)
        A = S + a_star*a_star / (4 * S)
        u, v, h = [], [], []
        if force_top:
            q = F(rng.randint(10, 55), 100)
            u.append((1 - A*q) / (1 - q*q))
            v.append(q*u[0])
            h.append(F(1))
        weights = [rng.randint(15, 30) for _ in range(n - len(v))]
        total = S - sum(v)
        for w in weights:
            a = w * total / sum(weights)
            x = F(rng.randint(34, 65), 100)
            y = x + a*(A - a)/x
            if y >= 1 or 2*a >= A:
                break
            u.append(x)
            v.append(a)
            h.append(y)
        if len(v) == n:
            return h, u, v
    raise ValueError('failed to construct a rational point')


def check_slice(h, u, v, a_star=F(1)):
    n = len(h)
    I = range(n)
    S = sum(v)
    A = S + a_star*a_star / (4*S)
    assert A > a_star >= 1 and 2*S > A and all(0 < g <= 1 for g in h)
    for i in I:
        assert v[i]*(A-v[i]) == u[i]*(h[i]-u[i]) and 2*v[i] < A
    p = [x/g for x, g in zip(u, h)]
    c = [x/g for x, g in zip(v, h)]
    R, r, ratios = rank(p, c)
    assert R == S/A and r == max(h)/A
    assert all(A*z == g for z, g in zip(ratios, h))
    assert 4*R*(1-R) == a_star**2/A**2 >= r*r
    pairs = list(combinations_with_replacement(I, 2))
    z = [x / S for x in v]
    t = [A-2*x for x in v]
    d = [(h[i]-2*u[i])/t[i] for i in I]
    assert all(1-y*y == (A*A-g*g)/(x*x) > 0 for y, g, x in zip(d, h, t))
    w0 = [S*z[i]*(1-z[i])/t[i] for i in I]
    H = sum(w0)
    B = [[(F(i == j)-w0[i]/H)*d[j] for j in I] for i in I]

    def unpack(y):
        M = [[F(0) for _ in I] for _ in I]
        for (i, j), x in zip(pairs, y):
            M[i][j] = M[j][i] = x
        return M, y[len(pairs):]

    def residual(y):
        M, w = unpack(y)
        C = sandwich(B, M)
        g = matvec(B, matvec(M, d))
        return [M[i][j]-C[i][j]-sum(w[k]*(F(i == k)-z[i])*(F(j == k)-z[j])
                                     for k in I) for i,j in pairs] + [
                                         w[i]+g[i]/H for i in I]

    m = len(pairs)+n
    cols = [residual([F(i == j) for i in range(m)]) for j in range(m)]
    rhs = [F(0)]*len(pairs)+z
    y = solve(list(zip(*cols)), rhs)
    M, w = unpack(y)
    assert residual(y) == rhs and min(w) > 0 and sum(w) == 1
    assert all(sum(row) == 0 for row in M)
    minor = [row[:-1] for row in M[:-1]]
    while minor:
        assert minor[0][0] > 0
        minor = [[x-row[0]*y/minor[0][0] for x, y in zip(row[1:], minor[0][1:])]
                 for row in minor[1:]]

    # Differentiate the original equations with unknowns (v_1,...,v_n,A).
    # This avoids assuming the derivative of the normalized variables z.
    jac = [[t[i]*F(i == j) for j in I]+[v[i]] for i in I]
    jac.append([2*S-A]*n+[-S])
    cols = [solve(jac, [(h[i]-2*u[i])*F(i == j) for i in I]+[F(0)]) for j in I]
    J = list(zip(*cols))
    Jz = [[J[i][j]-z[i]*sum(J[k][j] for k in I) for j in I] for i in I]
    assert Jz == B
    C = sandwich(J, M)
    rhs = [C[i][i]-M[i][i]-C[i][n] for i in I]
    rhs.append(sum(C[i][n]-sum(C[i][:n]) for i in I))
    dr = solve(jac, rhs)
    assert 2*S*sum(dr[:n])+sum(sum(row[:n]) for row in C[:n]) == -1
    # v_i = S z_i.  Check D z_i = 0 independently by the product rule.
    var_S = sum(sum(row[:n]) for row in C[:n])
    for i in I:
        cov_S_zi = (sum(C[i][:n])-z[i]*var_S)/S
        assert dr[i] == z[i]*sum(dr[:n]) + cov_S_zi
        for j in range(i+1,n):
            assert M[i][j]-C[i][j] == v[i]*dr[j]+v[j]*dr[i]
            assert (u[i]*u[j]-v[i]*v[j])/(h[i]*h[j]) == p[i]*p[j]-c[i]*c[j]
    return n*(n-1)//2


def check_perturbation(m, seed):
    rng = Random(seed)
    # Use arbitrary free entries and one or several saturated coordinates.
    p = [F(rng.randint(10, 90), 100) for _ in range(m)]
    c = [min(x,1-x)*F(rng.randint(3, 17), 40) for x in p]
    R, _, _ = rank(p,c)
    if R >= F(49,100):
        return 0
    weights = [rng.randint(1,8) for _ in range(rng.randint(1,4))]
    for w in weights:
        val = (F(1,2)-R)*w/sum(weights)
        c.append(val)
        p.append(val if rng.randrange(2) else 1-val)
    R, r, ratios = rank(p,c)
    assert R == F(1,2) and r == 1
    assert all(x < 1 for x in ratios[:m]) and min(ratios[m:]) == 1
    for i in range(m,len(p)):
        assert p[i]*(1-p[i])-c[i]**2 > 0

    # A generic indefinite off-diagonal form, with positive selected derivative.
    Q = [[F(0)]*len(p) for _ in p]
    for i in range(len(p)):
        for j in range(i):
            Q[i][j] = Q[j][i] = F(rng.randint(-5,9))
    Q[0][-1] = Q[-1][0] = (1 - dot(Q[0][:-1],c[:-1]))/c[-1]
    assert dot(Q[0], c) == 1
    for k in (10,20,40,80):
        eps = F(1,2**(4*k))
        new = [x - (eps if i >= m else 0) for i,x in enumerate(c)]
        new[0] += F(1,2**(3*k))
        R1, r1, _ = rank(p,new)
        if R1 > F(1,2) and 4*R1*(1-R1) < r1*r1:
            continue
        if dot(new,matvec(Q,new)) > dot(c,matvec(Q,c)):
            assert r1 < 1
            return 1
    raise AssertionError('failed endpoint perturbation')


def check_table(I, J):
    t, s = sum(I), sum(J)
    p = I+[1-x for x in J]
    a = I+J
    events = {}
    for i,j in product(range(-1,len(I)),range(-1,len(J))):
        B = tuple([int(i == k) for k in range(len(I))]+
                  [int(j != k) for k in range(len(J))])
        if i >= 0 and j >= 0:
            value = 2*I[i]*J[j]
        elif i >= 0:
            value = I[i]*(1-2*s)
        elif j >= 0:
            value = J[j]*(1-2*t)
        else:
            value = 1-t-s+2*t*s
        events[B] = value
    assert min(events.values()) >= 0 and sum(events.values()) == 1
    for mask in product((0,1),repeat=len(p)):
        y = [1-x if u else x for x,u in zip(p,mask)]
        c = [-x if u else x for x,u in zip(a,mask)]
        for i in range(len(p)):
            assert sum((B[i]^mask[i])*w for B,w in events.items()) == y[i]
            for j in range(i):
                z = sum((B[i]^mask[i])*(B[j]^mask[j])*w for B,w in events.items())
                assert z == y[i]*y[j]-c[i]*c[j]
    return len(events),2**len(p)


def check_two_groups(m, n, x, k, v):
    """Rational reconstruction of covariance, roots and an exchangeable law."""
    y = k-x
    if not (0 < x < m and 0 < y < n and v >= F(1,4)):
        return 0
    L, H = (x*(m-x)-v)/(m-1), (y*(n-y)-v)/(n-1)
    if min(L,H) < 2*v:
        return 0
    T = L+H
    sigma = L*H/T
    R = 1-v/sigma
    delta2 = R/sigma
    assert 0 <= R < 1 and 4*R*(1-R) >= delta2
    assert (L*(H/T)**2 + H*(L/T)**2)*delta2 == R
    assert (1/T - delta2*L*H/T**2)*L*H == v
    for s, t, r in [(m,x,L),(n,y,H)]:
        tau = 1/T + delta2*((T-r)/T)**2
        D, p = r/s, t/s
        assert D*(1-D*tau) == p*(1-p) and 2*D*tau <= 1
        assert r*(1-r*tau) == v and 2*r*tau >= 1
        assert D/r == F(1,s)
        assert tau <= 1/(4*v) <= 1
    # First group count has support in [a,b].  Mix the minimum and maximum
    # variance two-point laws with this mean and draw uniformly in each group.
    a, b = max(0,k-n), min(k,m)
    i = int(x)
    lo, hi = (x-i)*(i+1-x), (x-a)*(b-x)
    assert lo <= v <= hi
    t = (v-lo)/(hi-lo) if hi != lo else F(0)
    counts = [(i,(i+1-x)*(1-t)),(i+1,(x-i)*(1-t)),
              (a,t*(b-x)/(b-a)),(b,t*(x-a)/(b-a))]
    assert sum(w for _,w in counts) == 1
    assert all(w == 0 or (w > 0 and a <= s <= b) for s,w in counts)
    assert sum(w*s for s,w in counts) == x
    assert sum(w*(s-x)**2 for s,w in counts) == v
    assert sum(w*s*(k-s) for s,w in counts)/(m*n) == (x*y-v)/(m*n)
    for j, (s,t,r) in enumerate([(m,x,L),(n,y,H)]):
        f = lambda z: z if not j else k-z
        pair = sum(w*f(z)*(f(z)-1) for z,w in counts)/(s*(s-1))
        assert pair == (t*t-r+v)/(s*s)
    return 1


def checks():
    if not __debug__:
        raise RuntimeError('Do not use -O')
    slices = entries = 0
    for n, case in product(range(2,7),range(6)):
        entries += check_slice(*point(n,12000*n+case,case%2))
        slices += 1
    print('PASS heterogeneous weighted slices',slices,'pair identities',entries,flush=True)
    count = sum(check_perturbation(m,1900*m+i)
                for m in range(1,11) for i in range(20))
    print('PASS cusp perturbations',count,flush=True)
    rng = Random(551013)
    cases = atoms = masks = 0
    for n in range(1,8):
        for k in range(n+1):
            weights = [rng.randint(1,9) for _ in range(n)]
            a = [F(x,2*sum(weights)) for x in weights]
            u, v = check_table(a[:k],a[k:])
            cases += 1
            atoms += u
            masks += v
    print('PASS saturated tables',cases,'atoms',atoms,'sign flips',masks,flush=True)
    for m in range(3,1000,2):
        c2 = F(1,4*m)
        d = c2+F(1,4)
        R, r2 = m*c2/d,c2/(d*d)
        assert 4*R*(1-R) == r2 and R > F(1,2)
        assert F(m,4)-m*(m-1)*c2 == F(1,4)
        j = (m-1)//2
        assert F(j*j,m*(m-1)) == F(1,4)-c2
    print('PASS sharp odd families',499)
    slices = entries = 0
    for n, case in product(range(4,7),range(6)):
        a_star = F(21+case,20)
        entries += check_slice(*point(n,13000*n+case,case%2,a_star),a_star)
        slices += 1
    print('PASS weighted slices a_star>1',slices,'pair identities',entries,
          'normalized z identities',sum(6*n for n in range(4,7)),flush=True)
    total = sum(check_two_groups(m,n,F(j,4),k,F(v,16))
                for m,n in product(range(2,9),repeat=2)
                for k in range(1,m+n) for j in range(1,4*m)
                for v in [4,5,6,8,10])
    assert total > 1000
    print('PASS two-group covariance and count laws',total)
    for m,n in product(range(3,22,2),repeat=2):
        assert check_two_groups(m,n,F(m,2),(m+n)//2,F(1,4))
    print('PASS sharp odd two-group families',100)


if __name__ == '__main__':
    checks()
