"""Audit the continuous-domain reduction and local projected manifests.

This reads local metadata and code only. It never reads the archived weights.
Run python -B finite_projected_domain_audit.py [--batches 1 2 ...].
"""
import argparse
import ast
from collections import Counter
import csv
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
from math import comb, isqrt
from pathlib import Path
import re

import projected_laws as production
from projected_plan import TABLE

BASE = Path(__file__).resolve().parent


def qroots(d, n, j):
    """Rebuild the smaller root from the determinant of the tail block."""
    assert j >= 1 and j + 1 <= n and 2*(j+1) <= d
    D = d - 2*j - 1
    delta = F(j*(j+1), d*D)
    t = F(j, D)
    # P = - det / t^2 times d^2*n*j. Direct determinant of the 2 by 2 block.
    def det(b):
        S = F(d-1, D)*b
        return delta*(2*S - 1 - b/n) - (delta+t*b)**2
    A = d*d*n*j
    B = F(A, 1)*(det(F(-1))-det(F(1)))/(2*t*t)
    C = -A*det(F(0))/(t*t)
    assert B.denominator == C.denominator == 1
    B, C = int(B), int(C)
    assert A > 0 and B < 0 and C > 0
    disc = B*B - 4*A*C
    assert disc > 0 and disc % (d*d) == 0
    for b in map(F, (0, 1, 2)):
        assert A*det(b) == -t*t*(A*b*b + B*b + C)
    # Round sqrt(discriminant)/d at the precision of the plan.
    k = 10**15
    M = (disc//(d*d))*k*k
    r = isqrt(M)
    hi = F(-B*k - d*r, 2*A*k)
    lo = hi - F(d*int(r*r < M), 2*A*k)
    assert 0 < lo <= hi and 2*A*hi < -B
    assert det(lo) <= 0 <= det(hi)
    return lo, hi


def node(x):
    return x, x/(1-2*x)


def grid(x, y, text):
    return (x,) + tuple(decimal(s) for s in text.split()) + (y,)


def decimal(s):
    assert s.isdigit()
    return F(int(s), 10**len(s))


def orient(a, b, c):
    u, v = b[0]-a[0], b[1]-a[1]
    return u*(c[1]-a[1]) - v*(c[0]-a[0])


@lru_cache(None)
def polygon(g):
    """Solve the two tangent equations directly, then check the convex hull."""
    assert len(g) >= 2 and F(0) <= g[0] < g[-1] < F(1, 2)
    assert all(type(u) is F for u in g)
    slope = {u: 1/(1-2*u)**2 for u in g}
    offset = {u: node(u)[1]-slope[u]*u for u in g}
    points = [node(g[0])]
    for a, b in zip(g, g[1:]):
        assert a < b
        x = (offset[a]-offset[b])/(slope[b]-slope[a])
        y = slope[a]*x + offset[a]
        assert a < x < b and y == slope[b]*x + offset[b]
        points.append((x, y))
    points.append(node(g[-1]))
    pts = tuple(points)
    assert all(orient(pts[i-2], pts[i-1], pts[i]) > 0 for i in range(len(pts)))
    if g[0] == 0:
        assert pts[1][0] == pts[1][1] > 0
    return pts


@lru_cache(None)
def inside(small, large):
    """Point-in-convex-polygon test, independent of check_grid inequalities."""
    outer = polygon(large)
    assert all(orient(outer[i-1], outer[i], v) >= 0
               for v in polygon(small) for i in range(len(outer))), (small, large)
    return True


def endpoint_caps(g, a, c):
    """All vertices except the inherited outside face of each removed piece."""
    x, y = g[0], g[-1]
    assert x <= a <= y and x <= c <= y
    lcap = rcap = ()
    if x < a:
        left = tuple(t for t in g if t < a) + (a,)
        assert inside(left, g)
        lcap = polygon(left)[1:]
        assert node(a) in lcap and node(x) not in lcap
        if x == 0:
            assert lcap[0][0] == lcap[0][1] > 0
    if c < y:
        right = (c,) + tuple(t for t in g if t > c)
        assert inside(right, g)
        rcap = polygon(right)[:-1]
        assert node(c) in rcap and node(y) not in rcap
    return lcap, rcap


def reconstruct(d, n, spec, stats):
    j, stages, boxes = spec
    simplex = F(d+1-n, d)
    bracket = {k: qroots(d,n,k) for k in range(1, min(n,d//2))}
    stats.update(roots=len(bracket))
    if j:
        lo, hi = bracket[j]
        assert lo >= simplex and hi < 1
        assert all(upper <= lo for k, (_, upper) in bracket.items() if k != j)
        b = lo if lo == hi else F((lo*10**8).__floor__(), 10**8)
        V = lambda r: F(r*(d-r), d*(d-1))
        inner = V(j)/lo, V(j+1)/hi
        tmin, tmax = F(j+1)/(d*hi+j+1), F(j+1)/(d*lo+j+1)
        assert 0 < inner[0] < tmin <= tmax < inner[1] < F(1,2)
        assert F(2*j+1,2) < d*tmin <= d*tmax < n
        D = d - 2*j - 1
        # d*nu-j gives the conditional acceptance at position j+1.
        delta = F(j*(j+1),d*D)
        assert all(d*(F(d-1,D)*V(i)-delta)-j == i-j for i in (j,j+1))
        assert b <= lo and F(j,D)*lo > delta
    else:
        b = simplex
        assert all(upper <= b for _, upper in bracket.values())
    assert F(n,2*n-1) < b < 1 and b >= simplex
    T = (1-b)/(1-b/n)
    assert 0 < T < F(1,2) and (d+1)*T <= n
    assert (2*b-1-b/n)*node(T)[1] == 1-b
    assert stages[0][0] == 2
    lookup = {}
    for start, txt, budget in stages:
        assert type(start) is type(budget) is int
        assert 2 <= start <= d+1 and start not in lookup and budget >= 2
        lookup[start] = grid(F(0),T,txt), budget
    assert list(lookup) == sorted(lookup)
    rows = []
    previous = None
    for H in range(d+1,1,-1):
        g, budget = lookup[max(h for h in lookup if h <= H)]
        if previous:
            # A right endpoint in this grid becomes a zero-weight high label.
            assert inside(g, previous)
            stats.update(high_faces=1)
        r = min(d+1-H,budget)
        assert min(2,d+1-H) <= r <= d+1-H
        rows.append((f'high{H}', H, r, polygon(g)[1:-1], None))
        previous = g
    assert rows[0][2] == 0 and rows[-1][1] == 2
    if not j:
        txt, r = boxes
        g = grid(F(0),T,txt)
        assert inside(g, previous) and 2 <= r <= d
        rows.append(('regular',1,r,polygon(g)[1:-1],None))
        stats.update(simplex=1)
    elif boxes == 'equal-ratio':
        assert (d,n,j,b) == (40,14,6,F(7,10)) and bracket[7] == (b,b)
        assert F(d,n)*(1+b/n) == 3 and F(d,n)*(2*b-1-b/n) == 1
        assert F(d*(d-1),n*(n-1))*(2*b-1-b/n) == 3
        stats.update(rank_slice=1)
    else:
        stats.update(nested=1)
        x,y = F(0),T
        assert boxes
        for k,(keep,txt,r) in enumerate(boxes):
            g = grid(x,y,txt)
            assert inside(g,previous)
            free = polygon(g)[1:-1]
            assert 3 <= r <= d and (k == 0 or x > 0)
            if keep.startswith('split '):
                assert k == len(boxes)-1 and r >= 4
                other = int(keep.split()[1])
                assert abs(j-other) == 1 and other in bracket
                D2 = d-2*other-1
                z = F(other*(other+1),d*D2)
                for u in (lo,hi):
                    assert z*(2*F(d-1,D2)*u-1-u/n) >= (z+F(other,D2)*u)**2
                j0 = min(j,other)
                l,h = V(j0+1)/hi,V(j0+1)/lo
                assert V(j0)/lo <= x < l <= h < y <= V(j0+2)/hi
                left,right = endpoint_caps(g,h,l)
                for i,marks in enumerate(product(left,right)):
                    rows.append((f'split{i}',1,r-2,free,marks))
                stats.update(split=1)
                break
            if keep:
                left,right = keep.split()
                a = x if left == '*' else decimal(left)
                c = y if right == '*' else decimal(right)
            else:
                a,c = inner
            assert x <= a < c <= y and (x,y) != (a,c)
            assert x > 0 or x < a
            left, right = endpoint_caps(g,a,c)
            assert (node(a) in left) == (x < a)
            assert (node(c) in right) == (c < y)
            for i,mark in enumerate(sorted(set(left) | set(right))):
                rows.append((f'layer{k}p{i}',1,r-1,free,mark))
            stats.update(layers=1, inherited=int(x==a)+int(y==c))
            x,y,previous = a,c,g
        else:
            assert inner[0] <= x < y <= inner[1]
    stats.update(cells=1, rows=len(rows))
    return b,rows


@lru_cache(None)
def partition_count(H, degree):
    # Ferrers conjugation: partitions of degree with at most H parts.
    p = [1] + [0]*degree
    for j in range(1,min(H,degree)+1):
        for i in range(j,degree+1):
            p[i] += p[i-j]
    parts = list(production.parts_for(H,degree))
    assert len(parts) == len(set(parts)) == p[-1]
    assert all(1 <= len(v) <= H and sum(v) == degree and min(v) >= 1
               and v == tuple(sorted(v)) for v in parts)
    assert (degree,) in parts
    return p[-1]


def audit_row(d,n,b,row,entry,log):
    tag,H,r,vertices,mark = row
    assert r >= 0 and len(set(vertices)) == len(vertices) > 0
    key = f'proj{n}_d{d}_{tag}_' + sha256(repr((d,n,b,row)).encode('ascii')).hexdigest()[:16]
    assert entry['key'] == key and re.fullmatch('[0-9a-f]{64}',entry['sha256'])
    assert entry['size'] > 0
    p = comb(r+len(vertices)-1,r)
    assert entry['profiles'] == sum(entry['kinds'].values()) == p
    laws = 0
    for kind,count in entry['kinds'].items():
        assert type(count) is int and count > 0
        if kind in ('slots','binary'):
            assert (kind == 'binary') == (H == 1)
            laws += count
        else:
            assert H >= 2 and re.fullmatch('degree[0-9]+',kind)
            degree = int(kind[6:])
            assert 2 <= degree <= 256
            laws += count*partition_count(H,degree)
    assert entry['atoms'] >= entry['laws'] == laws > 0
    m = re.fullmatch(r'PASS (\S+) (\{.*\}) laws (\d+) atoms (\d+) s (\S+)',log)
    assert m and m[1] == key and ast.literal_eval(m[2]) == entry['kinds']
    assert int(m[3]) == laws and int(m[4]) == entry['atoms']


def audit_batch(batch,plans,seen,stats):
    f = BASE/f'projected_cert{batch}'
    records = json.loads(f.with_suffix('.json').read_text(encoding='utf8'))
    with f.with_suffix('.csv').open(encoding='utf8',newline='') as stream:
        csvrows = list(csv.DictReader(stream))
    replay = iter((BASE/f'projected_check{batch}.log').read_text(encoding='utf-8-sig').splitlines())
    assert records
    for rec,detail in zip(records,csvrows,strict=True):
        d,n = rec['d'],rec['n']
        assert (d,n) not in seen
        seen.add((d,n))
        b,rows = plans[d,n]
        assert str(b) == rec['b'] and detail == {k:str(v) for k,v in rec.items() if k!='rows'}
        aux = Counter()
        for row,entry in zip(rows,rec['rows'],strict=True):
            audit_row(d,n,b,row,entry,next(replay))
            for key in ('profiles','size','laws','atoms'):
                aux[key] += entry[key]
        assert all(rec[k] == v for k,v in aux.items())
        status = next(replay)
        prefix = f'PASS cell {d} {n} b {b} '
        assert status.startswith(prefix) and ast.literal_eval(status[len(prefix):]) == dict(aux)
        stats.update(aux)
        stats.update(rows=len(rows),cells=1)
    assert not list(replay)
    stats.update(batches=1)


def main():
    if not __debug__:
        raise RuntimeError('Assertions required')
    parser = argparse.ArgumentParser()
    parser.add_argument('--batches',type=int,nargs='+')
    batches = parser.parse_args().batches
    if batches is None:
        batches = sorted(int(p.stem[14:]) for p in BASE.glob('projected_cert[0-9]*.json'))
    assert batches
    plans = {}
    stats = Counter()
    for (d,n),spec in sorted(TABLE.items()):
        plans[d,n] = reconstruct(d,n,spec,stats)
        assert plans[d,n] == production.plan(d,n,spec), (d,n)
    print('PASS rational domains and full ordered plans',dict(stats))
    stats = Counter()
    seen = set()
    for batch in batches:
        audit_batch(batch,plans,seen,stats)
    print('PASS manifest, per-row log, counts, partitions',dict(stats))
    print('PLAN ONLY in this audit', ' '.join(f'{d}/{n}' for d,n in sorted(plans.keys()-seen)))
    print('Archived weights and file digests were not read or replayed.')


if __name__ == '__main__':
    main()
