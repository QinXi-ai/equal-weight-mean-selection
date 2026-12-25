"""Independent integer/rational checks for the weighted exchange extension."""
from csv import reader
from fractions import Fraction as F
from itertools import product
from pathlib import Path

from universal_geom_exchange import candidate
from universal_geom_guard import penalty, sqrt_up, down


def points():
    count = 0
    for i in range(1,9):
        for j in range(i,8*i+1):
            w = F(j,i)
            lam = penalty(w)
            assert 0 < lam <= 1
            assert lam == max(2*(k-w)/(k*(k-1)) for k in range(2,100))
            for u,v in product(range(10),range(20)):
                assert (2*v if u else 0) <= 2*min(w*u,v)+lam*v*(v-1)
                assert 2*int(u>0) >= 2*u-u*(u-1)
                count += 1
    return count


def adjacent_checks():
    checks, signed, normalized = 0, 0, 0
    for d in range(4,65):
        for n in range(4,50):
            for h in range(2,min(d//2,n)+1):
                arg = candidate(d,n,h)
                if arg is None:
                    continue
                B,t,p = arg
                y = n-d*t
                k = 2*B-1-B/n
                rest = (d-1)*(p-B*t)
                # Either the first or the second coordinate is the
                # original anchor. The second ordering permits repeats.
                for flip in (False,True):
                    A,x = (t,y) if flip else (y,t)
                    atoms = []
                    for l,pi in ((h-1,h-d*p),(h,d*p-h+1)):
                        for bit in (0,1):
                            pr = pi*F(l if bit else d-l,d)
                            if not pr:
                                continue
                            a,v = (bit,n-l) if flip else (n-l,bit)
                            atoms.append((a,v,l-bit,pr))
                    avg = lambda f:sum(pr*f(a,v,c) for a,v,c,pr in atoms)
                    mu = avg(lambda a,v,c:v)
                    e = mu-B*x
                    e0 = avg(lambda a,v,c:a)-B*A
                    R = avg(lambda a,v,c:v*(v-1))
                    signed += int(R>0)
                    assert e0+e+rest == n*(1-B)
                    assert R == k*x*x-(1-2*x)*e
                    assert avg(lambda a,v,c:(a-A)**2) == B*A*(1-A/n)
                    for w in (F(1),F(7,6),F(3,2),F(2),F(9,4),F(4)):
                        # Ordinary labels in these atoms are binary.
                        i0 = 2*avg(lambda a,v,c:a if v else 0)
                        ij = 2*avg(lambda a,v,c:c if v else 0)
                        assert i0 <= (n-1)*e+e0
                        assert ij <= w*(d-1)*e+rest
                        raw = (n-1)*e+e0+w*(d-1)*e+rest-n*(2*mu-R)+2*mu
                        compact = (w*(d-1)-2*n*(1-x))*e-n*(2*(1-F(1,n))*B*x-k*x*x-1+B)
                        assert raw == compact >= 0
                        checks += 1
                    if not t<=x<F(1,2):
                        continue
                    q = 1/B
                    T = n-A
                    Y = avg(lambda a,v,c:c)
                    assert Y*(Y-1) <= (d-2)*rest
                    assert Y >= (B-k*x/2)*(T-x)+(F(3,2)-x)*rest
                    assert rest/B >= (q-1)*T-sqrt_up(q*A*T/n)-e/B
                    s = F(0)
                    for _ in range(7):
                        y0 = (1-(1-F(1,n))*x/2)*(T-x)+(F(3,2)-x)*s
                        s = max(s, down(y0*(B*y0-1)/(d-2)))
                        assert s <= rest/B
                    normalized += 1
    return checks, signed, normalized


def interval_checks():
    count = 0
    for n,z,u,a,c in product((12,40,81,227),(F(1,8),F(1,4)),(F(1,3),F(2,5)),
                             (2,5,8),(9,11)):
        qmax = F(3,2)
        lo,hi = n-c,n-a
        M = max(F(v*(n-v),n) for v in range(lo,hi+1))
        if lo <= F(n,2) <= hi:
            M = F(n,4)
        assert sqrt_up(qmax*M)**2>=qmax*M
        for w in (F(1),F(3,2),F(12,5)):
            lam = penalty(w)
            previous = None
            for i in range(11):
                q = 1+F(i,20)
                r = 2-F(1,n)-q
                rest = max(F(1,20),(q-1)*lo-sqrt_up(qmax*M)-F(1,7))
                left = n*(2*(1-F(1,n))*z-r*z*z+1-q)
                right = lam*(r*u*(hi-z)-(1-2*u)*rest)
                if previous is not None:
                    assert previous > left-right
                previous = left-right
                for x in (z,u,(z+u)/2):
                    for A in (a,c,F(a+c,2)):
                        assert 2*x-r*x*x+1-q-2*x/(A+x) >= 2*z-r*z*z+1-q-2*z/(a+z)
                        if 4*A*x <= q*(A+x):
                            actual = (1/(A+x)-F(1,n))*(q-4*A*x/(A+x))
                            assert actual <= (1/(a+z)-F(1,n))*(qmax-4*a*z/(a+z))
                        count += 1
    return count


def data_rows(path):
    with Path(path).open(encoding='ascii') as f:
        rows = reader(f)
        next(rows)
        yield from rows


def independent_branches():
    cores = set()
    for fn in ('finite_bridge_switch_cores.csv','finite_bridge_extension_cores.csv'):
        for h,m,l,r,*_ in data_rows(fn):
            cores.add((int(h),int(m),F(l),F(r)))
    seen = set()
    for fn in ('universal_geom_cells1.csv','universal_geom_cells2.csv'):
        for d,n,h,tag,m,l,r in data_rows(fn):
            d,n,h,m = map(int,(d,n,h,m))
            l,r = F(l),F(r)
            assert (d,n) not in seen and 4<=h<n and 2*h<=d
            seen.add((d,n))
            if tag=='base':
                assert m in (2*h-1,2*h) and (l,r)==(m-1,m)
            else:
                assert tag=='switch' and (h,m,l,r) in cores
            # X=(a-sqrt(Q))/c is checked by sign and exact squares.
            D = d-2*h+1
            a = h*(2*n*(d-h)-D)
            Q = h*D*(4*n*(d-h)*(n-h)+h*D)
            c = 2*n*(h-1)
            def ge(x):
                s = a-c*x
                return s>=0 and s*s>=Q
            def le(x):
                s = a-c*x
                return s<=0 or s*s<=Q
            def X_from_J(j):
                return h*((d-h)*j+(h-1))/(d-h+(h-1)*j)
            assert ge(d+1-n) and ge(F(n*(d-n),n-1))
            assert le(F(n*(d-m),m-1)) and le(d)
            assert ge(X_from_J(l)) and le(X_from_J(r))
    for d,l,r in data_rows('finite_bridge_anchor.csv'):
        assert all(x!=int(d) or n<int(l) or (r and n>int(r)) for x,n in seen)
    return len(seen),len(set(x for x,n in seen))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Do not use -O')
    print('pointwise weights',points())
    print('adjacent checks, repeated tested labels, occupancy checks',*adjacent_checks())
    print('interval evaluations',interval_checks())
    print('independent branch and core comparisons, dimensions',*independent_branches())
    print('PASS')
