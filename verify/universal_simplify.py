"""Scalar checks for the finite table. Python standard library only."""
from collections import Counter
from csv import DictReader
from fractions import Fraction as F
from math import comb, factorial, isqrt, lcm
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O.")

HERE = Path(__file__).resolve().parent
P = F(5, 4)


def data(name):
    with (HERE / name).open(encoding="utf-8-sig", newline="") as stream:
        yield from DictReader(stream)


def sqrt_low(y, bits=24):
    return F(isqrt((y.numerator << (2*bits)) // y.denominator), 1 << bits)


def cubic_ok(c):
    """P(q)>=0 on [0,1]. Substitute q=x/(1+x), x>=0."""
    a, b, f, h = c
    b, f, h = 3*a+b, 3*a+2*b+f, a+b+f+h
    if min(a, h) < 0:
        return False
    if h == 0:
        return f >= 0 and (b >= 0 or b*b <= 4*a*f)
    if b >= 0 and f >= 0:
        return True
    disc = f*f - 3*b*h
    if disc <= 0:
        return True
    # The only possible positive local minimum is at (-f+sqrt(disc))/(3h).
    s = 27*h*h*a - 9*h*b*f + 2*f**3
    return s >= 0 and s*s >= 4*disc**3


def weights(deg):
    """Columns convert forward differences to scaled Bernstein coefficients."""
    basis = [1]
    rows = []
    for i in range(deg+1):
        rows.append([x * factorial(deg)//factorial(i) for x in basis] +
                    [0]*(deg-i))
        basis = [a - i*b for a,b in zip([0]+basis, basis+[0])]
    return [[x * factorial(i) * factorial(deg-i) for x in col]
            for i,col in enumerate(zip(*rows))]


TRANSFORM = {k: weights(k) for k in (8,11,14)}


def interpolate(values):
    """Homogeneous monomials X^i Y^(deg-i), given the values at (j,1)."""
    deg = len(values)-2
    cols = []
    for col in zip(*values):
        diff = list(col)
        top = []
        for _ in range(deg+1):
            top.append(diff[0])
            diff = [v-u for u,v in zip(diff, diff[1:])]
        assert diff == [0]
        cols.append([sum(x*y for x,y in zip(row,top))
                     for row in TRANSFORM[deg]])
    return list(zip(*cols))


def certify(rows, level=0):
    """Only the water parameter is bisected. The q direction is exact."""
    if all(cubic_ok(row) for row in rows):
        return 1, level
    if level >= 14 or not cubic_ok(rows[0]) or not cubic_ok(rows[-1]):
        return 0, level
    left, right = [], []
    while rows:
        scale = len(rows)-1
        left.append(tuple(x << scale for x in rows[0]))
        right.append(tuple(x << scale for x in rows[-1]))
        rows = [tuple(x+y for x,y in zip(a,b)) for a,b in zip(rows, rows[1:])]
    w, dw = certify(left, level+1)
    if not w:
        return 0, dw
    z, dz = certify(right[::-1], level+1)
    if not z:
        return 0, dz
    return w+z, max(dw,dz)


def raw_cubic(d,n,t,b,H,h,extra,ray=False):
    """Independent rational substitution against the integer evaluator."""
    e, T, theta = 1-b, n*b, F(n,d+1)
    k = 2*b-1-b/n
    L, N, G = 1-2*t, n-d*t, e-(1-b/n)*t
    s = d*t*G/(L*N)
    D = n*e*((1-t/theta)**2 - h*h*(t/theta)**2)
    A = n*G*D + k*t*t*N*(2*n*G+k*N)
    m = (T+P)*(e+s)**2
    m1 = m + F(3,2)*(4*b*b-H*(e+s)**2+(T+P-5)*(e-s)**2)
    C = P + (5-P)*m/m1
    I = 4*b*(1+P/T)
    assert m1 > 0
    values = []
    for z in range(4):
        Z = (4*b*b*(L*N)**2 - I*n*d*t*N*G*G
             - H*(n*G+k*t*N*z)**2 - C*((n-2*d*t)*G+k*t*N*z)**2)
        if ray and z == 1:
            return Z*m1*(L*N)**2
        val = D*(1-2*t*z)*Z + I*k*t*t*N*z*z*(A+k*t*N*D*z)
        if extra:
            val = val*D*(d-1) + I*k*t*t*N*A*(4*k*t*N+8*t*D)*z**3
        values.append(val*m1*(L*N)**2)
    return values


def cubic_proof(d,n,extra=False,validate=False,ray=False):
    assert not (extra and ray)
    theta = F(n,d+1)
    b = F(d+1-n,d)
    T = n*b
    k = 2*b-1-b/n
    rho2 = (1-2*theta)*(1-d*theta/n)
    h = sqrt_low(rho2)
    assert h > 0 and h*h <= rho2
    r4 = sqrt_low(sqrt_low(T))
    assert 0 < r4 and r4**4 <= T
    H = F(4,3)+F(19,2)/(T*r4)
    I = 4*b+F(5,n)
    # Jensen gives s<=s(t*) with t*=theta/(1+sqrt(rho2)).
    # An upper bound follows from the equivalent tau=2*t*(1-t*) formula.
    v = theta/(1+h)
    tau = 2*v*(1-v)
    smax = (1-b/n)*(tau-theta)/(1-2*tau)
    assert 0 < theta <= tau < F(1,2) and T >= F(5,2) and b > F(1,2)
    assert b/n+max(smax,1-b)**2 < b*b
    assert T+P > 5 and T+P > F(3,2)*H and (T+P-5)*(1-b)**2 <= 8*b*b
    R = n*d
    B, E, K = int(R*b), int(R*(1-b)), int(R*k)
    assert (B,E,K)==(R*b,R*(1-b),R*k)
    scale = lcm(4,H.denominator,I.denominator)
    ii, hh = int(scale*I), int(scale*H)
    aa = int(4*scale*(T+P))
    assert aa == 4*scale*(T+P)
    hn, hd = h.numerator,h.denominator
    degree = 8 if ray else 14 if extra else 11
    if ray:
        # T_*(d) increases from this d on, and n-T_*(d)>=1/2.
        ell = sqrt_low(F(d+1-2*n))
        assert d+2-4*n+2*ell >= 0 and (2*n-1)*(1+ell) >= d
    values = []
    for X in range(degree+2):
        # Y=1. All integers. t=u/v. D has been enlarged using the lower root.
        u = n*hd*X
        v = (d+1)*(hn*(X+1)+hd*X)
        L, N, G = v-2*u,n*v-d*u,E*v-(R-B//n)*u
        D = n*E*(d+1)**2 * hn**2 * (2*X+1)
        A = n*G*D*v + K*u*u*N*(2*n*G+K*N)
        LN = L*N
        plus2,minus2=(E*LN+d*u*G)**2,(E*LN-d*u*G)**2
        # m0,m1 have common scale 8*scale*R^2*v^4.
        m0 = 2*aa*plus2
        m1 = m0 + 3*(16*scale*B*B*LN*LN-4*hh*plus2+(aa-20*scale)*minus2)
        assert m1 > 0
        # cc = C*(4*m1), z_j scaled by 4*scale*m1*R^2*v^4.
        cc = 5*m1+15*m0
        x, y, w = n*G*v,(n*v-2*d*u)*G,K*u*N
        z0 = 4*m1*(4*scale*B*B*LN*LN-ii*n*d*u*N*G*G-hh*x*x)-scale*cc*y*y
        z1 = -2*w*(4*m1*hh*x+scale*cc*y)
        z2 = -w*w*(4*m1*hh+scale*cc)
        if ray:
            if validate:
                val = raw_cubic(d,n,F(u,v),b,H,h,False,ray=True)
                assert val*(32*scale**2*R**4*v**degree) == z0+z1+z2
            values.append((z0+z1+z2,0,0,0))
            continue
        J = 4*m1*ii*K*u*u*N
        p = [D*v*z0, D*(v*z1-2*u*z0), D*(v*z2-2*u*z1)+J*A,
             -2*u*D*z2+J*w*D]
        if extra:
            p = [a*D*v*(d-1) for a in p]
            p[3] += J*A*(4*K*u*N*v+8*u*D)
        if validate:
            raw = raw_cubic(d,n,F(u,v),b,H,h,extra)
            factor = 32*scale**2*R**(6 if extra else 5)*v**degree
            assert all(sum(a*z**i for i,a in enumerate(p)) == val*factor
                       for z,val in enumerate(raw)), (d,n,X,extra)
        values.append(p)
    return certify(interpolate(values))


def onset(n):
    """Least integer d with 32(d+2) >= 48n + (16n+33)*sqrt(n)."""
    m = n*(16*n+33)**2
    return (48*n+isqrt(m-1))//32-1


def direct(d,n):
    """Test the shorter bound of universal_high_water_ZH.md before Jensen."""
    if 4*(d-1)**2 < n**3 or d+1 <= 2*n:
        return 0
    b = F(d+1-n,d)
    a = 1-F(2*n,d+1)
    e = 1-b
    if b <= F(1,2) or b*n <= 1 or b*b <= b/n+(e/a)**2:
        return 0
    B = n*e*e/(4*b*a)
    C = e*e/(b*b*a*a*(1-1/(2*b*n-1)**2))
    delta = 4*(1-B)-(C/B)*(1+4*B*a*(1+a))
    if 2*(d-1)-3*n >= 0 and (2*(d-1)-3*n)**2 >= n*(n+4)**2:
        assert delta > 0
        return 2
    return int(delta > 0)


def verify_registry():
    groups = {}
    for suffix,expected in (("minimum",1115),("frontier",552)):
        pts = {(int(z["d"]),int(z["n"]))
               for z in data(f"universal_geom_{suffix}1.csv") if not int(z["h"])}
        assert len(pts) == expected
        groups[suffix] = pts
    points = set.union(*groups.values())
    assert len(points) == 1667 and {n for d,n in points} == set(range(12,136))
    minima = {n:min(d for d,k in points if k==n) for n in range(12,136)}
    assert all(minima[n] < minima[n+1] for n in range(12,135))
    print("minimum d, in order n=12..135")
    for k in range(12,136,16):
        print(k,*(minima[n] for n in range(k,min(k+16,136))))
    for ray in (False,True):
        depth = leaves = 0
        for n,d in minima.items():
            w,m = cubic_proof(d+int(ray),n,extra=(not ray and n==111),
                              validate=True,ray=ray)
            assert w, (d,n,ray)
            leaves += w
            depth = max(depth,m)
        print("PASS", "all d from minimum+1" if ray else "minimum only",
              len(minima),"leaves",leaves,"depth",depth,"full rational cross-check")
    for name,pts in groups.items():
        depth = leaves = 0
        extra = []
        for d,n in sorted(pts):
            w,m = cubic_proof(d,n)
            if not w:
                w,m = cubic_proof(d,n,extra=True)
                extra.append((d,n))
            assert w, (d,n)
            leaves += w
            depth = max(depth,m)
        print("PASS direct checks",name,len(pts),"leaves",leaves,"depth",depth,
              "degree 14",extra)
    return minima


def legacy_allocation(minima):
    counts = {d:Counter() for d in (511,728)}
    basics = Counter()
    projection = Counter()
    hard, seen = set(), set()
    for z in data("table_index_v21.csv"):
        d = int(z["d_first"])
        start = int(z["n_first"])
        if not (32 <= d <= 728 and start>=12):
            continue
        assert int(z["d_last"]) == d
        method, src = z["method"],z["source"]
        if method == "projection":
            n = start
            p = (n+1+isqrt(n))//2
            first = n+p+isqrt((n-1)*p*(n-p)-1)
            if d < first:
                projection["below simplex onset"] += 1
            else:
                projection["passed" if cubic_proof(d,n,extra=True)[0]
                           else "uncertified"] += 1
        if method == "geometry" and ("_four" in src or "_rotate" in src):
            hard.add((d,start))
        if start > 135:
            continue
        last = min(135,int(z["n_last"] or 135))
        for n in range(start,last+1):
            if d < minima[n]:
                continue
            assert (d,n) not in seen
            seen.add((d,n))
            for end in counts:
                if d<=end:
                    counts[end][method,src] += 1
            if method != "water":
                basics[method,direct(d,n)] += 1
    assert projection == Counter({"below simplex onset":38,"uncertified":18})
    print("v21 projection",dict(projection))
    print("v21 hard trees",len(hard),"inside rays",len(hard & seen))
    assert not (hard & seen)
    for end,cs in counts.items():
        print("v21 d=32.."+str(end),dict(sorted(cs.items())))
        print("covered outside old water",sum(v for (method,_),v in cs.items()
                                                if method!="water"))
    print("v21 beyond old water, 2=old algebra, 1=discriminant, 0=new only",
          dict(sorted(basics.items())))
    assert sum(counts[728].values()) == len(seen) == 37014
    assert sum(counts[511].values()) == 18735


if __name__ == "__main__":
    legacy_allocation(verify_registry())
