"""Exact W <= D_V/2 proof for all 72 rectangles of review_r8_check1.json.

The 72 water receipts are read as inputs. No small-variance checker,
interval guard, network access or nonstandard package is required.
"""
from ast import literal_eval
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LOCK = json.loads((ROOT/'review_r8_check1.json').read_bytes())
Q = F(1, 4)
DELTA = F('.68')/64
STEP = F('.19')
GRID = 10**10


def row(s):
    return tuple(map(F, s.split()))


# R_end, T/N, C/N, upper C/N, U, b, eta, cut, fall, upper S.
COMMON = row('9     .479 .218 1    .53 .802 .142 .175 .29 .563')
GROUPS = [
    row('8.375 .479 .438 .872 .62 .802 .177 .175 .10 .557'),
    row('9     .479 .388 .93  .60 .802 .155 .185 .29 .555'),
    row('9     .528 .218 .50  .53 .823 .142 .185 .29 .563'),
]


def up(x):
    y = F(1+isqrt((GRID*GRID*x)//1), GRID)
    assert y*y > x >= (y-F(1,GRID))**2
    return y


def million(v):
    return -((-v*10**6)//1)


def lines(name):
    data = (ROOT/name).read_bytes()
    assert sha256(data).hexdigest() == LOCK['files'][name], name
    return data.decode('utf-8-sig').splitlines()


def inputs():
    records = {}
    for name in LOCK['files']:
        if not ((name.startswith('shm_r8_') and '_fraction_' in name) or
                (name.startswith('shm_high1_') and name.endswith('_replay_axis.log'))):
            continue
        data = lines(name)
        starts = [i for i, s in enumerate(data) if s.startswith('PASS sector ')]
        assert starts
        for i, k in zip(starts, starts[1:]+[len(data)], strict=True):
            start = data[i].split()
            params = tuple(map(F, start[2:7]))
            R, end, x, z, width = params
            assert F(start[-1]) == 2*(1/R-1/end)*(z-x)
            result, = [s.split() for s in data[i:k] if s.startswith('PASS ')
                       and ' boxes ' in s and ' volume ' in s]
            assert F(result[1]) == R
            key = params + tuple(map(F, result[2:4]))
            assert key not in records
            records[key] = {a: F(v, 10**6) for a, v in literal_eval(data[i+1]).items()}
    assert len(records) == len(LOCK['rows']) == 72
    assert set(records) == {tuple(map(F, v)) for v in LOCK['rows'].values()}
    assert "f0=F('.19')" in lines('guard_axis_shift.py')
    counts = Counter()
    bands = {}
    for key, p in records.items():
        R, end, x, z, width, c, fall = key
        assert 8 <= R < end <= 9 and 0 <= x < z <= F('.797')
        assert p['scale'] == 8 and p['defect'] == F('.68') and p['e'] == F('.91')
        assert p['x'] == x and p['z'] == z and p['H']*R > 2
        assert p['V'] <= F('10.72') and p['tau'] < F(1,3)
        assert width > 0 and F('10.72')-Q+DELTA < F('10.5')
        index = 0 if c == F('.175') else 1 if x < F('.5') else 2
        counts[index] += 1
        bands.setdefault((R,end), []).append((x,z))
        for constants in [COMMON, GROUPS[index]]:
            top, t, C, Cmax, U, b, eta, cut, decay, sc = constants
            assert end <= top and t <= p['T'] and C <= p['C'] and U <= p['U']
            assert b <= p['b'] and eta <= p['eta'] and 0 < p['S'] <= sc
            assert min(p['Tup'], 1/(4*x) if x else F(2)) <= Cmax
            assert 0 <= fall < 1
            for y in (0, F('.91')):
                assert c*c*(1-fall*y) >= cut*cut*(1-decay*y) > 0
    assert [counts[i] for i in range(3)] == [7, 23, 42]
    top = F(8)
    for (R,end), ztop in zip(sorted(bands), row('.789 .786 .780 .775'), strict=True):
        assert R == top
        top = end
        last = F(0)
        for x, z in sorted(bands[R,end]):
            assert last == x
            last = z
        assert last == ztop
        # Intersection with the analytic onset in universal_high_water_ZH.md.
        lhs = 2*ztop*(R**3-1)-3*R**2
        assert lhs > 0 and ztop*lhs**2 >= (R**3+4*R*ztop)**2
    assert top == 9
    print('PASS 72 R8 rectangles, groups 7 23 42, 4 analytic water joins')


def loss(constants, l, h, x=F(0), z=F(2), *, scaled=False):
    # B in [l,h], a in [x,z]. If scaled, B*r^2 <= 64*h too.
    end, t, C, Cmax, U, b, eta, cut, fall, sc = constants
    assert 0 <= l < h and 0 <= x < z
    u = max(U, b-(Q+h)/(C*64))
    T = max(t*64, 4*x*u/(1-b)**2)
    tb = max(t/end, T/end**3)
    assert 0 < tb < Q
    A = min(z, 2*Q-tb+(Q+h)/(2*u*T)+up((1-2*tb)*(Q+h)/(u*T)))
    if x > A:
        return F(0)
    # j(a)=max(.28,S-(1-S)*a), optionally truncated by the pointwise bound.
    # j is nonincreasing and a+j is nondecreasing, so use a=A for both.
    j = max(F('.28'), sc-(1-sc)*A)
    if scaled:
        w = h/(2*u)
        j = min(j, w+up(w*w+h*A/u+h*8*(1-2*eta)*up(Cmax/u**3)/2))
    rho = (A+j)/2
    y = min(F('.91'), rho)
    if l:
        y = min(y, (3*Q-eta/6)*(1+Q/l))
    c2 = cut**2*(1-fall*y)
    m = y*min(1, h/STEP**2)/c2
    P = T-(1-eta)*m
    assert P > 1 and 0 < j <= 1
    d = m/(T*P)
    assert 0 <= d < 4
    p = rho if scaled else y
    rr = p/(c2*max(l, STEP**2)*T*P)
    w1 = (up(p)+up(rr)/4)**2
    w2 = rho+max(p/j, 2*Q)/(2*u*P)+(1+(rho/j)**2)*rr/16
    return min(w1,w2)/(1-d/4)


def prove():
    knots = row('0 .1 1 3 6 10.5')
    first = F('.68')
    estimates = []
    for lo, hi in zip(knots, knots[1:]):
        w = loss(COMMON, lo, hi)
        assert (w < first if not lo else (1-w)*lo > DELTA)
        estimates.append(million(w))
    print('PASS W/B upper per million', *estimates, 'last four impossible')
    knots = row('0 .4 .45 .48 .5 .52 2')
    assert COMMON[-1]/(1-COMMON[-1]) < knots[-1]
    for i, group in enumerate(GROUPS):
        last = first
        estimates = []
        for limit in row('.52 .5'):
            h = DELTA/(1-last)
            w = max(loss(group, F(0), h, x, z, scaled=True)
                    for x, z in zip(knots, knots[1:]))
            assert w < limit
            estimates.append(million(w))
            last = limit
        print('PASS group', i+1, 'W/D upper per million', *estimates)
    k = F('.215')
    q = 1/(4*k)-1
    assert STEP+(Q-STEP)*F('.64')**2 <= k
    assert (1+q)/2 < 1-Q
    for v in (2*Q-2*k,2*Q):
        assert k+q*(2*Q-v)**2 <= Q-4*DELTA*v
    print("PASS 5 B intervals and 36 scaled estimates, W <= D_V/2 for V' < 1/4")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    inputs()
    prove()
