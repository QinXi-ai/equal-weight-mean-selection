"""Independent identities and rational end conditions for rows 1 through 5.

No support search or law files. --inventory reads local replay receipts.
"""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import argparse
import json
from finite_branch_review_audit import Poly


def rays():
    # Directly check the two formulas after translating the largest atom.
    signs = set()
    for s in product((-1,1),repeat=4):
        e = s[0]*s[1]*s[2]*s[3]
        v = tuple(e*x for x in s)+(e,)
        signs.add(v)
        neg = {j for j,x in enumerate(v) if x<0}
        assert len(neg)%2==0
        assert sum(v)**2-1 == {0:24,2:0,4:8}[len(neg)]
        for a,b in combinations(range(5),2):
            weight = sum(x for j,x in enumerate(v) if j not in (a,b))**2-1
            assert weight == 8*int(not neg or neg=={a,b} or
                                     neg==set(range(5))-{a} or neg==set(range(5))-{b})
    assert len(signs)==16
    print('PASS four-label ray formulas on all 16 sign points')


def identities():
    d,b,e,a = [Poly.var(i) for i in range(4)]
    u = 1-b*e
    kap = 2*b-1-b*e
    # Clear 2*d^2 in the projected F_1 formula.
    left = (2*d*(d-2*a)*(b*a*(1-a*e)+(a-1)*(a-2))
            +2*d*(3-2*a)*a*(d*(1-b)-u*a)-(2*d-(d*b+2)*a)**2)
    assert left == a*a*(2*d*(d-3)*kap-(d*b-2)**2)
    for dim,B,D,K0 in ((4,4,8,6),(5,2,5,4)):
        K = K0-e
        gap = 4*D*(K*b-1)-(D*b+B)**2
        assert gap*dim*(dim-3) == (16 if dim==4 else 10)*(
            2*dim*(dim-3)*kap-(dim*b-2)**2)
        # Jensen substitution z = dim*a/(dim-2*a) with denominators cleared.
        v = a*(dim-2*a)+(2*a-3)*dim*a
        assert (v+(2*a-4)*(dim-2*a))*a*(K*a-D)==(
            a*a+B*a-D)*((2-e)*v-2*e*a*(dim-2*a))
    T = 1-2*a
    # U=1/2-a, B=2U(U+e).
    assert (1-2*e-T*(T+2*e)+4*(e-a)) == 4*a*(e-a)
    print('PASS Jensen, probability margin and subset square polynomials')


def inequalities():
    def lower(d,n,b):
        e = F(1,n) if n else F(0)
        c = (d*b-2)**2/(2*d*(d-3))
        assert 2*b-1-e*b < c
        return c
    assert lower(5,0,F('.507'))>F('.014')
    lower(4,4,F('.578'))
    lower(5,5,F('.577'))
    assert F(693,1000)/F('.014') == F('49.5') < 54
    assert 2*(5-2)*(2*5-1)==54 and 2*(4-2)*(2*4-1)==28
    assert 2-F('.4')-1-2*F('.4')*(F('.4')+F('.25'))==F('.08')
    assert F('.48')/(1-2*F('.48'))==12
    def water(d,n,upper,lower,strict=True):
        # (sqrt(upper)-sqrt(lower))^2 <= 4*n*sig/(d-1).
        sig = min(F(1,5),F(1,n))
        x = upper+lower-4*n*sig/(d-1)
        assert x<=0 or x*x<=4*upper*lower
        if strict:
            assert x<0 or x*x<4*upper*lower
    water(4,4,F('1.256'),F('.011'))
    water(4,5,F('1.3'),F(0))
    water(5,5,F('1.3'),F('.038'))
    water(5,6,F('1.25'),F('.014'))
    water(5,4,F('1.25'),F('.05'),False)
    for a in (F(5,6),F(2)):
        assert F(4,7)*a*(1-a/4)-a*a/25>F(1,4)
    for d,n,b,W in ((4,4,F('.578'),F('5.1')),
                     (5,5,F('.577'),F('6.4')),
                     (5,4,F('.6'),F('5.5'))):
        k = d-1 if n==d else 3
        assert (n-b)/(1-b)-k>=W
        for j in range(3,n+1):
            assert 4*(j-2)*W*(W-j-1)>=j*(j-3)**2
    # Exact maximum of phi(pR) for p in [1/4,7/25].
    lo,hi = F(1,4),F('.28')
    for r in range(5):
        x,y = lo*r,hi*r
        q = x//1
        assert q==y//1
        dist = max(x-q-F(1,2),q+F(1,2)-y,F(0))
        assert dist**2>=F((r-2)**2,30)
    assert F('.6')*F('2.08')*hi*(1-hi)>F(1,4)
    assert F('.6')*F('2.08')*lo*(1-lo)==F('.234')>F(1,4)-F('.6')/30
    print('PASS water caps, low-label variance, high capacities and final rounding')


def inventory():
    src = Path(__file__).resolve().parent
    keys = {f'n{n}_{suffix}' for n in range(4,12) for suffix in ('scalar','d4','d5')}
    plan = json.loads((src/'baseline_plan1.json').read_bytes())['size']
    records = {}
    with (src/'shm_baseline_full1.jsonl').open(encoding='utf-8') as f:
        for line in f:
            row = json.loads(line)
            if row.get('key') in keys:
                k = row['key']
                assert k not in records
                records[k] = row['data']
                assert records[k]['bytes']==plan[k]
    assert records.keys()==keys
    counts = (len(keys),sum(plan[k] for k in keys),sum(v['laws'] for v in records.values()))
    assert counts==(24,921289,8997)
    print('HISTORICAL files, bytes, laws',*counts)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    p = argparse.ArgumentParser()
    p.add_argument('--inventory',action='store_true')
    args = p.parse_args()
    rays()
    identities()
    inequalities()
    if args.inventory:
        inventory()
