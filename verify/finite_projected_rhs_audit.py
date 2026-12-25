"""Independent algebra checks on the projected plans, without weight files.

For every plan row, compare the pure and two-symbol quadratic interpolation
profiles and a mixed profile to the original virtual raw moments. Test the
Bernstein map on each mixed high-label profile, including a single positive
part and repeated positive indices. Uses only the Python standard library.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations

import projected_laws as pl
from projected_plan import TABLE


def raw(n, b, H, groups, c, fixed, scale):
    """Evaluate the *unprojected* raw matrix with all free inputs rescaled."""
    alpha = 1+b/n
    k = 2*b-alpha
    theta = (1-b)/(1-b/n)
    eta = 1-b
    pairs = []
    for i,(t,f) in enumerate(groups):
        u = scale if i < len(groups)-fixed else 1
        pairs.append((u*t,u*k*f))
    y = [F(1)]
    y += [s*(alpha*t+z)/2 for s,(t,z) in zip(c,pairs)]
    for i,(x,z) in enumerate(pairs):
        for j,(v,w) in enumerate(pairs[i:],i):
            if j != i or c[i] > 1:
                y.append(c[i]*(c[j]-(i==j))*(x*w+v*z)/2)
    if H == 1:
        return y
    X = n-H*theta-sum(s*x for s,(x,z) in zip(c,pairs))
    Y = n-b-H*eta-sum(s*z for s,(x,z) in zip(c,pairs))
    corr = [x*z+(k*x-z)/2 for x,z in pairs]
    q = X*Y-sum(s*v for s,v in zip(c,corr))
    y.append(theta)
    y += [s*(x*eta+theta*z)/2 for s,(x,z) in zip(c,pairs)]
    if H >= 3:
        y.append(theta*eta)
    y.append(q)
    # Independently extract all linear coefficients from the full raw matrix.
    y += [(alpha*X+Y)/2,(eta*X+theta*Y)/2,eta*X+theta*Y+(k*X-Y)/2]
    y += [s*((x*Y+z*X)/2+d) for s,(x,z),d in zip(c,pairs,corr)]
    return y


def projected(n,b,H,D,points,c,fixed):
    r = sum(c)-fixed
    L = D-fixed
    assert min(2,L) <= r <= L
    a = F(L,r) if r else F(1)
    v = F(L*(L-1),r*(r-1)) if r >= 2 else F(1)
    ys = [raw(n,b,H,points,c,fixed,s) for s in (0,1,-1)]
    return [z+a*(u-t)/2+v*((u+t)/2-z) for z,u,t in zip(*ys,strict=True)]


def full(n,b,H,c,y):
    """Infer the coefficients that the compressed equality system leaves out."""
    cuts = [(i,j) for i,u in enumerate(c) for j in range(i,len(c)) if i != j or u > 1]
    h = len(c)
    p = y[1:h+1]
    data = y[1+h+len(cuts):]
    assert len(data) == h+2+int(H>=3)
    theta = data[0]
    A = data[1:h+1]
    q = data[-1]
    C = theta*(1-b)
    U = dict(zip(cuts,y[h+1:h+1+len(cuts)],strict=True))
    B = [(n-1)*p[i]-H*A[i]-sum(v for edge,v in U.items() if i in edge) for i in range(h)]
    E = n-sum(p)-H*theta
    L = (n-1)*theta-sum(A)-(H-1)*C
    S = (n-1)*E-sum(B)-(H-2)*L-q
    return y+[E,L,S]+B


def bernstein(n,b,H,c,truth,parts,stats):
    """Rebuild group totals including the separate within-group factorial row."""
    h = len(c)
    y = iter(truth)
    assert next(y) == 1
    p = [next(y) for _ in c]
    U = {(i,j):next(y) for i,m in enumerate(c) for j in range(i,h) if i<j or m>1}
    theta = next(y)
    A = [next(y) for _ in c]
    C = theta*(1-b)
    if H >= 3:
        assert next(y) == C
    q,E,L,S = [next(y) for _ in range(4)]
    B = [next(y) for _ in c]
    assert next(y,None) is None
    ell = Counter(parts)
    positive = tuple(sorted(ell))
    exp = positive
    low = c
    if len(parts) < H:
        ell[0] = H-len(parts)
        exp = (0,)+positive
        low = c+(ell[0],)
    high = tuple(ell[r] for r in positive)
    e = sum(parts)
    out = [F(1)]+p+[ell[r]*(theta+E*F(r,e)) for r in exp]
    assert sum(out[1:]) == n
    diag = {r:ell[r]*(S*F(r,e)+q*F(r*(r-1),e*(e-1))) for r in exp}
    normal = all(t >= 0 for t in diag.values())
    for i in range(h):
        out.extend(U[i,j] for j in range(i,h) if (i,j) in U)
        out.extend(ell[r]*(A[i]+B[i]*F(r,e)) for r in exp)
    for i,r in enumerate(exp):
        for s in exp[i:]:
            if r == s == 0 and ell[r] == 1:
                continue
            off = C + L*F(r+s,e)+q*F(r*s,e*(e-1))
            value = ell[r]*(ell[s]-(r==s))*off
            if r == s:
                value += diag[r]
                if ell[r] > 1:
                    normal &= value >= diag[r]
                    stats.update(concentration_tests=1)
            out.append(value)
    out += [diag[r] for r in positive if ell[r] > 1]
    normal &= min(out) >= 0
    got = pl.bernstein(n,b,H,c,truth[:-h-3],parts)
    if normal:
        assert got is not None
        u,v,rhs = got
        assert (u,v) == (low,high)
        assert [F(w,rhs[0]) for w in rhs] == out
        stats.update(bernstein_vectors=1,bernstein_entries=len(out))
    else:
        assert got is None
        stats.update(expected_negative_tests=1)


def basis(r,pts):
    if not r:
        yield ()
        return
    for u in pts:
        yield (u,)*r
    if r > 1:
        for u,v in combinations(pts,2):
            yield (u,)*(r-1)+(v,)


def audit_row(d,n,b,row,stats):
    _,H,r,pts,mark = row
    fixed = () if mark is None else (mark if type(mark[0]) is tuple else (mark,))
    mixed = tuple(t for i,t in enumerate(pts) for _ in range(r//len(pts)+(i<r%len(pts))))
    profiles = set(basis(r,pts))
    stats.update(basis=len(profiles))
    profiles.add(mixed)
    for prof in profiles:
        freq = Counter(prof)
        ordinary = tuple(sorted(freq,key=lambda v:-freq[v]))
        groups = ordinary+fixed
        c = tuple(freq[v] for v in ordinary)+(1,)*len(fixed)
        c0,y = pl.one(n,b,H,d+1-H,prof,mark)
        assert c == c0
        truth = projected(n,b,H,d+1-H,groups,c,len(fixed))
        assert truth == (y if H == 1 else full(n,b,H,c,y)), (d,n,row,prof)
        stats.update(profiles=1,exact_entries=len(truth))
        if prof != mixed or H == 1:
            continue
        tests = {(2,), (1,1), (2,3), (3,3), (1,)*H, (1,)*(H-1)+(2,)}
        if H >= 3:
            tests.add((1,1,2))
        if H >= 5:
            tests.add((1,1,2,3,3))
        for p in tests:
            bernstein(n,b,H,c,truth,p,stats)
    stats.update(rows=1)


def guard_probes():
    """One high group, two equal labels. Isolate the two interval guards."""
    n,b = 6,F(3,4)
    T = (1-b)/(1-b/n)
    # For (1,1) and no low labels, the individual off-diagonal is f.
    # The group has deterministic total 6 and diagonal sum B=30-2*f.
    def probe(f):
        q = 2*(f-(n-1)*T)
        return pl.bernstein(n,b,2,(),[F(1),T,q],(1,1))
    assert probe(-1) is None                  # B=32 > 30.
    assert probe(0) == ((),(2,),[1,6,30,30])
    assert probe(9) == ((),(2,),[1,6,30,12])
    assert pl.check_bern(n,probe(0),[1,[[0,1],[1,18]]]) == 1
    assert pl.check_bern(n,probe(9),[1,[[0,1]]]) == 1
    assert probe(10) == ((),(2,),[1,6,30,10])
    try:
        pl.check_bern(n,probe(10),[1,[[0,1]]])
    except AssertionError:
        pass
    else:
        raise AssertionError('Expected rejection of B=10 < minimum 12')
    # Singletons have no distinct-label product to test. Even with a negative
    # formal off-diagonal for that one label, the diagonal determines its group.
    v = pl.bernstein(n,b,2,(),[F(1),T,F(-100)],(2,))
    assert v is not None and v[:2] == ((1,),(1,))
    print('PASS synthetic high group B=10,12,30,32 and singleton guard')


def main():
    if not __debug__:
        raise RuntimeError('Assertions required')
    guard_probes()
    stats = Counter()
    for (d,n),spec in sorted(TABLE.items()):
        b,rows = pl.plan(d,n,spec)
        for row in rows:
            audit_row(d,n,b,row,stats)
        stats.update(cells=1)
    print('PASS projected RHS vs virtual raw moments at 0,1,-1',dict(stats))
    print('No archived laws read.')


if __name__ == '__main__':
    main()
