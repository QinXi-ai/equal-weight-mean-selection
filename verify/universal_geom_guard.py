"""Exchange and occupancy inequalities at a hypothetical global maximum.

The public Guard has the same API as finite_bridge_geometry.Geometry.
Input X must be an outward enclosure of d times a legal lower branch.
See UNIVERSAL_GEOMETRY_ZH.md, Sections 15, 17 and 18.
"""
from fractions import Fraction as F
from math import isqrt

from finite_bridge_geometry import Geometry, choose, X_interval


SCALE = 1 << 52


def sqrt_up(v):
    assert v >= 0
    z = isqrt(v.numerator*SCALE*SCALE//v.denominator)
    return F(z + (z*z*v.denominator < v.numerator*SCALE*SCALE), SCALE)


def down(v):
    return F(v.numerator*SCALE//v.denominator, SCALE)


def penalty(w):
    """Optimal lambda such that 2(k-w)_+ <= lambda*k*(k-1)."""
    assert w >= 1
    k = (2*w)//1
    return 2*(k-w)/(k*(k-1))


def upper_error(n, q, a, z, u):
    """Upper bound for e_i/B over A>=a, z<=x<=u<1/2 and 1/B<=q.

    A negative value certifies exclusion. The monotone comparison in x
    is valid for a>=2 and n>=2, and in q for all x in this interval.
    """
    assert a >= 2 and 0 < z <= u < F(1,2)
    if a+z > n or 4*a*z > q*(a+z):
        return F(-1)
    r = 2-F(1,n)-q
    v = (1/(a+z)-F(1,n))*(q-4*a*z/(a+z))
    lhs = 2*z-r*z*z+1-q-2*z/(a+z)
    if lhs > 0 and lhs*lhs > v:
        return F(-1)
    return min((sqrt_up(v)-lhs)/(2*(1-u)), (1-F(1,n))*u*u/(1-2*u))


class Guard(Geometry):
    def repeat(self, a, c, z, u):
        d, n = self.d, self.n
        b = self.lam
        q = 1/b
        r = 2-F(1,n)-q
        if u <= z:
            return 'pair'
        if a < 2 or u >= F(1,2) or r <= 0:
            return None
        eu = upper_error(n, q, a, z, u)
        if eu < 0:
            return 'dual'
        lo = max(z, n-c)
        hi = min(d*u, n-a)
        if lo > hi:
            return 'capacity'
        el = F(0)
        if lo > (n-1)*u:
            den = d-n+1+2*(n-1)*u-2*lo
            if den <= 0:
                return 'repeats'
            el = r*z*(lo-(n-1)*u)/den
            if el > eu:
                return 'dual-repeats'
        # Remaining tails have total mass between (lo-u)_+ and hi-z.
        # Eliminate the anchor mass by the centered anchor second moment.
        top = min(hi, max(lo, F(n,2)))
        rem = max(F(0), (q-1)*lo-sqrt_up(q*top*(n-top)/n)-eu)
        left = n*(2*(1-F(1,n))*z-r*z*z+1-q)
        # The first weight has zero or nonpositive error coefficient
        # at x=u whenever it is strictly larger than one.
        a0 = max(F(1), 2*n*(1-u)/(d-1))
        values = [(w, penalty(w), w*(d-1)-2*n*(1-u))
                  for w in dict.fromkeys((a0, F(1), F(3,2), F(2), F(3)))]
        def excludes(rem):
            total = r*u*(hi-z)-(1-2*u)*rem
            return any(left > lam*total+k*(eu if k >= 0 else el)
                       for _, lam, k in values)
        if excludes(rem):
            return 'weighted'
        # A second lower bound on the normalized sum of errors uses
        # the occupied count among the d-1 remaining tail labels.
        # The iteration must start from a q-INDEPENDENT lower bound.
        occ = F(0)
        init = (1-(1-F(1,n))*u/2)*max(F(0),lo-u)
        for _ in range(7):
            y = init+(F(3,2)-u)*occ
            if b*y <= 1:
                break
            t = down(y*(b*y-1)/(d-2))
            if t <= occ:
                break
            occ = t
            if occ > rem and excludes(occ):
                return 'occupancy'
        return None

    def exchange(self, a, c, z):
        u = 1/(4*self.lam-1/a)
        if u <= z:
            return 'pair'
        if a >= 2 and u < F(1,2):
            mode = self.repeat(a,c,z,u)
            if mode:
                return mode
            # Keep the valid part of the cap from the upper error bound.
            left, right = z, u
            for _ in range(6):
                mid = (left+right)/2
                if upper_error(self.n, 1/self.lam, a, mid, right) < 0:
                    right = mid
                else:
                    left = mid
            u = right
            mode = self.repeat(a,c,z,u)
            if mode:
                return mode
            if (c-a)*16 <= self.n:
                # Splitting x may close a box which still loses too much
                # in the factor u*(hi-z) and the error coefficient.
                count = 8 if (c-a)*128 <= self.n else 3
                step = (u-z)/count
                for i in range(count):
                    if self.repeat(a,c,z+i*step,z+(i+1)*step) is None:
                        break
                else:
                    return 'split-tail'
        return super().exchange(a,c,z)

    def certify(self, z, depth=12, trace=None):
        return super().certify(z, depth, trace)


def test_cell(d, n, z):
    h = choose(d,n)
    X = X_interval(d,h,F(1,n))
    assert 2 <= h < n and 2*h <= d and X >= d+1-n
    guard = Guard(d,n,X)
    trace = []
    mode = guard.certify(z,trace=trace)
    return mode, guard.stats, trace


if __name__ == '__main__':
    import sys
    if not __debug__:
        raise RuntimeError('Do not use -O')
    args = sys.argv[1:]
    cases = [(50,31,45,'0.2832'), (64,27,27,'0.276'), (64,81,227,'0.262'),
             (80,47,51,'0.255'), (90,48,51,'0.2487')]
    if args:
        cases = [(int(args[0]),int(args[1]),int(args[2]),args[3])]
    for d, lo, hi, z in cases:
        passed = 0
        for n in range(lo,hi+1):
            mode, stats, trace = test_cell(d,n,F(z))
            if mode == 'exchange':
                passed += 1
            if mode != 'exchange' or lo == hi:
                print(d,n,z,mode,dict(stats),trace[-1:] if trace else '',flush=True)
        print('d',d,'n',lo,hi,'z',z,'passed',passed,'of',hi-lo+1,flush=True)
