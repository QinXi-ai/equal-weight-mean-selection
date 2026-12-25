"""Cross-check R10 to R30 interval outputs at the adjacent proof interfaces.

The water logs print conservative constants at 10^-6. Enclose the exact
start volume of the next guard without executing those Python guards.
Does not re-certify interval leaves or replace refreshing their receipts.
"""
import ast
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LOCK = json.loads((ROOT/'high_fraction1.json').read_bytes())
UNIT = F(1, 10**6)
SCALE = 10**10
QUARTER = F(1, 4)


def read(name, digest):
    data = (ROOT/name).read_bytes()
    assert sha256(data).hexdigest() == digest, name
    return data.decode('utf-8-sig')


def logs(index):
    j = LOCK['jobs'][index]
    return read(j['output'], j['reference']).splitlines()


def floor(x):
    return F((x*SCALE)//1, SCALE)


def ceil(x):
    return -floor(-x)


def j(u):
    t = F('.7')-u
    assert 0 < t <= F('.7')
    return F(14,15)*t*t*(F('.5')-3*t/4+t*t)


def peak(R, z, b, ell):
    bn = b*R**2/z
    assert bn >= 4 and 0 < ell < F('.5')
    new = (1-1/(2*bn-1)**2)/4
    old = j(1/(bn-1))
    assert old <= j(F(0)) == F('.21266') < F(12,49) <= new
    assert (1-1/bn)/4 <= new
    J = new if R < 15 else (1-1/bn)/4 if R == 15 else old
    if R < 20:
        J = floor(J)
    return ceil((F('1.5')-ell)**2/((1+2*ell)*J))


def caps(lines):
    data = {}
    for line in lines:
        if ' <= ' in line:
            name, comp, v, slash, denom, *_ = line.split()
            assert comp == '<=' and slash == '/' and denom == '1000000'
            assert name not in data
            data[name] = int(v)*UNIT
    return data


def guard(data, R):
    assert 0 < data['energy'] < 1 and 0 < data['R'] < F('.5')
    assert 0 < data['ratio'] <= 1 and data['eps'] < 1
    if R < 30:
        assert 0 < data['act'] <= 1 and 0 < data['anchor'] <= 1
        assert 0 < data['X'] < F('.5')
        assert data['ik'] < F('.5') and data['iS'] <= F('.7')
        if R >= 12:
            assert data['small'] <= F('.35')
    else:
        assert data['activation'] < 1 and data['epsA'] < 1
        assert data['small'] < F('.28')


def sectors(ix, count):
    lines = logs(ix)
    indices = [i for i, l in enumerate(lines) if l.startswith('PASS sector ')]
    assert len(indices) == count
    boxes = active = 0
    max_r = max_x = max_e = max_q = F(0)
    for i, k in zip(indices, indices[1:]+[len(lines)], strict=True):
        R, end, x, z = map(F, lines[i].split()[2:6])
        p = {key: int(v)*UNIT for key, v in ast.literal_eval(lines[i+1]).items()}
        rec, = [l.split() for l in lines[i:k] if l.startswith('PASS ')
                and ' boxes ' in l and ' volume ' in l]
        assert F(rec[1]) == R and p['z'] == z
        cut, fall = map(F, rec[2:4])
        data = caps(lines[i:k])
        guard(data, R)
        max_r = max(max_r, data['R'])
        max_x = max(max_x, data['X'])
        max_e = max(max_e, data['energy'])
        max_q = max(max_q, data['ratio'])
        # The first guard exports lower b and ell; both increase the
        # strength of the second guard and decrease its variance ceiling.
        vhi = peak(R, z, p['b'], p['ell'])
        vlo = peak(R, z, p['b']+UNIT, p['ell']+UNIT)
        vol = F(rec[-1])
        v = vol/p['e'] + QUARTER - p['defect']/R**2
        assert vlo <= v <= vhi < p['T']*R**2*p['b'] and v == floor(v)
        assert vhi-vlo < F('.0001')
        # Positivity before moving a single coordinate at the optimum.
        m = p['e']/(cut**2*(1-fall*p['e']))
        assert p['T']*R**2-(1-p['eta'])*m > 2*p['tau']
        assert p['H']*R > 2 and p['b'] > F('.5') and p['Gmin'] >= 0
        assert p['beta']+2*p['g'] < 1 and 3*p['tau'] < 1
        assert 2*(1+p['sig'])*p['tau'] < 1
        if R < 15:
            assert 0 < p['S'] < 1 and 3*p['tcap'] < 1
        else:
            den = min(p['pair']-UNIT-p['beta'], (p['g']-UNIT)**2)
            assert den > 0 and (1+p['beta']/den)**2 < 2
        if R < 18:
            cap = 280 if R < 12 else 435 if R < 15 else 620
            assert F('1.90')*end**2/(1-z/R**2) < cap
        boxes += int(rec[5])
        active += int(rec[5])-int(rec[7])
    print('PASS job', ix, count, 'variance ceilings enclosed, residual boxes', boxes,
          'retained', active, 'upper R X energy ratio per million',
          *(int(v/UNIT) for v in (max_r, max_x, max_e, max_q)))
    return boxes


def last():
    py = 'review_local_mass.py'
    tree = ast.parse(read(py, LOCK['sources'][py]))
    raw, = [ast.literal_eval(s.value) for s in tree.body
            if isinstance(s, ast.Assign) and getattr(s.targets[0], 'id', '') == 'raw']
    lines = logs(3)
    indices = [i for i, l in enumerate(lines) if l.startswith('PASS ')]
    assert len(indices) == 2
    for i, k in zip(indices, indices[1:]+[len(lines)], strict=True):
        rec = lines[i].split()
        R = int(rec[1])
        assert R in (20,25)
        end = R+5
        z, t, C, U, H, b, kap, g, pair, tau, sig, delta, e = map(F, raw[R].split())
        beta = z/R**2
        q = (1-beta)*H
        root = F(isqrt((q*SCALE**2)//1), SCALE)
        assert root**2 <= q < (root+F(1,SCALE))**2
        eta = (2*root-2*H/R)/end
        v = peak(R, z, b, eta/3)
        assert F(rec[-1]) == e*(v-QUARTER+delta/R**2)
        assert v < b*t*R**2
        assert (1+beta/min(pair-beta, g*g))**2 < 2
        c, fall = map(F, rec[2:4])
        assert t*R**2-(1-eta)*e/(c*c*(1-fall*e)) > 2*tau
        guard(caps(lines[i:k]), R)
        print('PASS R', R, 'exact volume', rec[-1], 'residual boxes', rec[5])
    lines = logs(4)
    rec = lines[2].split()
    assert rec[:3] == ['PASS','residual','boxes']
    assert F(rec[-1]) == (F('10.72')-QUARTER+F('.61')/900)*F('.785')
    guard(caps(lines), 30)
    print('PASS R 30 exact volume', rec[-1], 'residual boxes', rec[3])
    lines = logs(5)
    assert lines[1] == 'PASS shifted rounding rational boxes 768 covered 0 96/125'
    values = caps(lines)
    assert max(values[k] for k in ('activation','eps','max_state','energy','normalized')) < 1
    print('PASS redundant R 60 receipt, 768 intervals')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    assert [sectors(i, k) for i, k in [(31,10), (0,6), (1,5), (2,5)]] == [
        9883, 11456, 39128, 4250]
    last()
