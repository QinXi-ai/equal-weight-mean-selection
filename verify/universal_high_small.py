"""Independent scalar proof of W <= D_V/2 in the small-variance case.

Only water and peeling constants enter. No interval engine or old
small-variance checker is imported. Run with python -I -S -B.
"""
from ast import literal_eval, parse, Assign
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
GRID = 10**10
Q = F(1, 4)
HALF = 2*Q
END = F('10.5')
ROWS = [
    # R, end (0 = infinity), T/N, C/N, upper C/N, U, b, eta, delta, e, cut, fall, step
    "8 9     .57  .218 .353 .53 .834 .143 .68 .91  .185 .29 .19",
    "9 9.4   .484 .24  1    .60 .821 .137 .60 .87  .175 .29 .21",
    "9.4 10  .496 .24  1    .60 .827 .130 .60 .87  .170 .29 .21",
    "10 12   .49  .25  2    .60 .834 .090 .55 .846 .161 .29 .21",
    "12 15   .51  .25  2    .70 .858 .075 .51 .82  .156 .29 .21",
    "15 0    .53  .25  2    .78 .884 0    .49 .805 .120 .25 .18",
]
CUTS = [
    "0 .08 .17 .6 1.48 1.7 10.5",
    "0 .05 .1 .13 .2 .55 .75 1.45 1.6 2 10.5",
    "0 .05 .1 .45 1.65 10.5",
    "0 .04 .07 .12 .5 1 2.1 10.5",
    "0 .04 1 10.5",
    "0 .5 10.5",
]
ROWS = [tuple(map(F, s.split())) for s in ROWS]
CUTS = [tuple(map(F, s.split())) for s in CUTS]


def sqrt_up(x):
    result = F(isqrt((x*GRID**2)//1)+1, GRID)
    assert result**2 > x >= (result-1/F(GRID))**2
    return result


def million(x):
    return -((-10**6*x)//1)


def loss(row, lo, hi, *, scaled=False):
    """B_s in [lo,hi]. If scaled, B_s*r**2 <= hi*R**2 as well."""
    R, end, t, C, Cmax, U, b, eta, delta, e, cut, fall, f = row
    assert 0 <= lo < hi <= END
    T = t*R**2
    V = Q + hi
    u = max(U, b-V/(C*R**2))
    tbar = t/end if end else F(0)
    A = HALF-tbar + V/(2*u*T) + sqrt_up((1-2*tbar)*V/(u*T))
    # D <= B_s and D*r <= hi*r_end, or hi*R after contraction.
    j = F(1)
    if scaled or end:
        Dr = hi*(R if scaled else end)
        cap = hi/(2*u)
        j = min(j, cap+sqrt_up(cap**2 + hi*A/u +
                                Dr*(1-2*eta)*sqrt_up(Cmax/u**3)/2))
    yD = (A+j)/2
    y = min(e, yD)
    if lo:
        y = min(y, (3*Q-eta/6)*(1+Q/lo))
    assert 0 < j <= 1 and 0 < y <= yD and y < 1
    c2 = cut**2*(1-fall*y)
    m = (y/c2)*min(F(1), hi/f**2)
    P = T-(1-eta)*m
    assert P > 1
    d = m/(T*P)
    assert 0 <= d < 4
    # D' = B_s or D_V. s = upper E_c/(U D').
    def bound(s):
        rr = s/(c2*max(lo, f**2)*T*P)
        unsigned = (sqrt_up(s)+sqrt_up(rr)/4)**2
        signed = yD + max(s/j, HALF)/(2*u*P) + (1+(yD/j)**2)*rr/16
        return min(unsigned, signed)/(1-d/4)
    return bound(y), bound(yD)


def prove():
    total = 0
    for row, cuts in zip(ROWS, CUTS, strict=True):
        R, *_, delta, e, cut, fall, f = row
        assert cuts[0] == 0 and cuts[-1] == END
        w = F('.69') if R < 15 else F('.88')
        excluded = 0
        values = []
        for lo, hi in zip(cuts, cuts[1:]):
            wb, wd = loss(row, lo, hi)
            values.append(million(wb))
            if (1-wb)*lo > delta/R**2:
                excluded += 1
            else:
                assert wb < w, (R, lo, hi, wb)
        # W <= w B_s and V' < 1/4 imply B_s*r**2 < delta/(1-w).
        refinement = []
        for limit in map(F, ('.56', '.51', '.5')):
            hi = delta/((1-w)*R**2)
            wb, wd = loss(row, F(0), hi, scaled=True)
            assert wb <= wd < limit, (R, w, wd, limit)
            refinement.append(million(wd))
            w = limit
        total += len(cuts)-1
        print("PASS R", R, "W/B upper per million", *values,
              "excluded", excluded, "W/D refinements", *refinement)
    print("PASS", total, "closed B intervals and", 3*len(ROWS),
          "scaled refinements, W <= D_V/2 for V' < 1/4")


def checked(path, digest):
    from hashlib import sha256
    data = (ROOT/path).read_bytes()
    assert sha256(data).hexdigest() == digest, path
    return data.decode('utf-8-sig')


def assign(src, name):
    matches = [stmt.value for stmt in parse(src).body
               if isinstance(stmt, Assign) and getattr(stmt.targets[0], 'id', '') == name]
    value, = matches
    return value


def compare(row, a, end, x, z, p, cut, fall, step, scale):
    R, R1, t, C, Cmax, U, b, eta, delta, e, c, drop, f = row
    assert R <= a and (not R1 or a < end <= R1)
    assert p['T'] >= t and p['C'] >= C and p['U'] >= U and p['b'] >= b
    assert p.get('eta', F(0)) >= eta
    assert p['defect'] <= delta and p['e'] <= e and step >= f
    assert x < z <= scale['z']
    assert min(F(2), p.get('Tup', F(2)), 1/(4*x) if x else F(2)) <= Cmax
    assert Q > p['defect']/a**2 > 0 and F('10.72')-Q+delta/R**2 < END
    assert all(cut**2*(1-fall*y) >= c**2*(1-drop*y) > 0 for y in [F(0), e])
    small = F('.64') if R == 8 else F('.35')
    assert step+(Q-step)*small**2 <= F('.215')
    assert F('.18') <= step <= F('.21')


def inputs():
    lock = json.loads((ROOT/'high_fraction1.json').read_bytes())
    r9 = json.loads((ROOT/'review_r9_check1.json').read_bytes())
    def source(name):
        return checked(name, lock['sources'][name])
    def receipt(i):
        job = lock['jobs'][i]
        return checked(job['output'], job['reference']).splitlines()
    raw = literal_eval(assign(source('review_local_mass.py'), 'raw'))
    keys = 'z T C U H b kap g pair tau sig defect e'.split()
    spec = {i: dict(zip(keys, map(F, s.split()), strict=True)) for i, s in raw.items()}
    lines = receipt(12)
    assert len(lines) == 2*len(spec)
    for ix, (i, p) in enumerate(spec.items()):
        head = lines[2*ix].split()
        assert head[:4] == ['PASS', 'r', '>=', str(i)] and F(head[-1]) == 2*p['z']/i
        bounds = literal_eval(lines[2*ix+1].split('1e6 ')[1])
        for name in keys[1:7]:
            assert bounds[name] >= 10**6*p[name]
        for name in keys[7:]:
            assert bounds[name] <= 10**6*p[name]
        assert bounds['Vmax'] <= 10720000 and p['H']*i > 2
        assert F('1.90')/(1-p['z']/i**2) < 2
        assert 0 < p['defect']/i**2 <= F('.68')/64
        assert p['b']*i**2/p['z'] >= 4 and p['b']*p['T']*i**2 > F('10.72')
        assert 2*(1+p['sig'])*p['tau'] < 1 and p['pair'] < p['b']**2
        assert 1-p['z']/i**2 > 2*p['g'] and 3*p['tau'] < 1
    # The union of the original signed, sector, range and residual regimes
    # uses the last scalar row. All other rows keep their actual cut and step.
    def step(name):
        value = assign(source('guard_'+name+'.py'), 'f0')
        return F(literal_eval(value.args[0]))
    def sectors(lines, name):
        indices = [i for i, line in enumerate(lines) if line.startswith('PASS sector ')]
        assert indices
        for i, j in zip(indices, indices[1:]+[len(lines)], strict=True):
            a, end, x, z = map(F, lines[i].split()[2:6])
            p = {k: F(v, 10**6) for k, v in literal_eval(lines[i+1]).items()}
            record, = [s.split() for s in lines[i:j] if s.startswith('PASS ')
                       and ' boxes ' in s and ' volume ' in s]
            assert F(record[1]) == a and p['z'] == z
            assert p.get('x', x) == x
            row, = [r for r in ROWS if r[0] <= a and (not r[1] or end <= r[1])]
            scale = spec[int(p.get('scale', a))]
            assert p['defect'] == scale['defect'] and p['e'] == scale['e']
            compare(row, a, end, x, z, p, F(record[2]), F(record[3]), step(name), scale)
            yield row[0]
    counts = {r[0]: 0 for r in ROWS}
    for i, name in [(27,'axis_shift'), (28,'axis_shift'), (29,'axis_shift'),
                    (30,'axis_shift'), (32,'joint_shift'), (31,'affine_shift'),
                    (0,'anchor_shift'), (1,'signed_shift'), (2,'sector_cost')]:
        for R in sectors(receipt(i), name):
            counts[R] += 1
    for k in r9['rows']:
        if not k.startswith(('a', 'b')):
            continue
        path = 'shm_r9_fraction_'+k+'.log'
        lines = checked(path, r9['files'][path]).splitlines()
        for R in sectors(lines, 'joint_shift'):
            counts[R] += 1
    assert list(counts.values()) == [11, 15, 12, 10, 6, 10]
    print('PASS preconditions for', sum(counts.values()), 'closed sectors',
          *(str(k)+'='+str(v) for k, v in counts.items()))
    for R, end in [(20, 25), (25, 30)]:
        line, = [s.split() for s in receipt(3) if s.startswith('PASS '+str(R)+' ')]
        p = spec[R]
        compare(ROWS[-1], R, end, F(0), p['z'], p, F(line[2]), F(line[3]),
                step('range_cost'), p)
    # For r>=30 use z<=.666 and the R=30 water row, then the looser
    # constants of guard_local_mass. The fixed tolerance is .61/900.
    p = spec[30]
    assert p['z'] <= F(2,3)
    assert p['T']*900 >= 405 and p['C']*900 >= 270 and p['H']*30 >= F('15.5')
    assert p['U'] >= F('.895') and p['b'] >= F('.936') and p['kap'] >= F('.87')
    assert p['g']*30 <= F('1.90') and p['pair']*900 <= F('3.61')
    assert p['tau'] <= F('.12') and p['defect'] <= F('.61') and p['e'] <= F('.785')
    compare(ROWS[-1], 30, 0, F(0), p['z'], p, F('.12'), Q, step('local_mass'), p)
    print('PASS R20, R25 and R30 to infinity, including the looser residual constants')


def integer_margin():
    k = F('.215')
    delta = F('.68')/64
    q = 1/(4*k)-1
    assert HALF*(1+q) < 1-F(1,4)
    for dist in (HALF-2*k, HALF):
        assert k + q*(HALF-dist)**2 <= Q-4*delta*dist
    print('PASS integer variance margin for H >= 2, delta <= .68/64')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    inputs()
    prove()
    integer_margin()
