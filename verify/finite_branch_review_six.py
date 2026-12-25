"""Direct arithmetic for the dimension-six analytic bound.

Only the integer polynomial class and rational arithmetic are needed.
--inventory additionally reads two local historical receipt files.
"""
import argparse
from fractions import Fraction as F
from pathlib import Path
import json
from finite_branch_review_audit import Poly

LEFT,RIGHT,C = F('.5168'),F('.579'),F('.484')


def kap(b):
    return (b-F(1,3))**2


def q(b):
    return 2*b-1-kap(b)


def cap():
    assert q(LEFT)<0<q(RIGHT)-RIGHT/6
    assert q(F('.578'))<F('.578')/6
    assert 2-2*(RIGHT-F(1,3))>F(1,6)
    b = F('.578')
    for x in (F('.9'),F('2.7')):
        assert 4*b*x*x-(24*b-5)*x+6<0
    assert 4*b*F('2.7')>6
    assert F('.6')*(2*b+F(5,6))>1
    t = Poly.var(0)
    X,Y = 5168+5790*t,10000*(1+t)
    K = (3*X-Y)**2
    Q = 9*(2*X-Y)*Y-K
    # b=X/Y. Multiply the cap polynomial by 250*81*Y^4.
    R = 9*X*Y*(121*(9*Y*Y-Q)+2250*(X-Y))-363*K*Q
    assert set(R)=={(i,0,0,0) for i in range(5)} and min(R.values())>0
    print('PASS d=6 anchor and cap coefficients',*(R[i,0,0,0] for i in range(5)))


def coupled():
    # After multiplying by b and b^2 respectively, H_j and R have no denominator b.
    x = Poly.var(0)
    b = 1*x
    al9 = 18*b-(3*b-1)**2
    # 2025 b^2 R, 135 b H_minus and 135 b H_plus.
    R = 360*b-16*al9-135*b*b
    A = 45*b-4*al9+60*b-45*b*b
    B = 45*b-4*al9+180*b-270*b*b
    assert R==(3*b-4)**2
    assert A==-(3*b-4)*(3*b+1)
    assert B==-(234*b*b-129*b-4)
    assert R*(30*b-al9)-A*A==Poly(0)
    assert R*(90*b-al9)-B*B==-2025*b*b*(3*b-2)*(9*b-4)
    # C0= (S_-+S_+-alpha-H_- H_+/R)/(10 b^2).
    assert (2*(4-3*b)*(R*(60*b-al9)-A*B)
            == 450*b*b*(3*b-1)*R)
    for t in (LEFT,RIGHT):
        assert F('.55')<5*(3*t-1)/(2*(4-3*t))<1
        assert 3*t-2<0<9*t-4
        X = F(8,3)-F('3.3')*t
        Y = F('14.52')*t-8
        assert F(4,3)-t<=X<1 and Y<1
        assert 1-X-Y+F('.55')*X*Y>0
    print('PASS d=6 coupling signs, asymmetric limits and determinants')


def singles():
    for m,z in ((1,F('.20')),(2,F('.33'))):
        e = F(1,6)
        r = 5-m
        assert (F(7,3)-C-m*z)/r>F('.39')
        assert (1-2*e)/(1-2*z)**2 < F(5,3)/(1-2*C)
        def value(y):
            U = C+m*z+r*y-2
            G = (2-U-4*e+(1-2*e)*(C/(1-2*C)+m*z/(1-2*z))
                 -2*U*(U+e)/(1-2*C))
            change = -r*(1+(4*U+2*e)/(1-2*C))
            return ((1-2*y)*G+(1-2*e)*r*y,
                    -2*G+(1-2*y)*change+(1-2*e)*r)
        for a,b in ((F('.39'),F('.45')),(F('.45'),F('.50'))):
            left,dl = value(a)
            right,dr = value(b)
            coeffs = left,3*left+(b-a)*dl,3*right-(b-a)*dr,right
            assert min(coeffs)>0
            print('PASS d=6 cubic m',m,'from',a,'to',b,'coefficients',*coeffs)


def inventory():
    keys = {f'n{n}_d6' for n in range(6,12)}
    base = Path(__file__).resolve().parent
    plan = json.loads((base/'baseline_plan1.json').read_bytes())['size']
    rec = {}
    with (base/'shm_baseline_full1.jsonl').open(encoding='utf-8') as f:
        for line in f:
            obj = json.loads(line)
            if obj.get('key') in keys:
                k = obj['key']
                assert k not in rec and obj['data']['bytes']==plan[k]
                rec[k] = obj['data']
    assert rec.keys()==keys
    print('HISTORICAL files, bytes, laws',len(rec),sum(plan[k] for k in keys),
          sum(v['laws'] for v in rec.values()))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    p = argparse.ArgumentParser()
    p.add_argument('--inventory',action='store_true')
    args = p.parse_args()
    cap()
    coupled()
    singles()
    if args.inventory:
        inventory()
