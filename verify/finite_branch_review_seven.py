"""Exact arithmetic for d=7, n>=8.  Only the Python standard library is used."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json


# Lower and upper budget (None means infinity), then z1, x1, z2, x2.
ROWS = (
    (8,8,'.085','.473','.251','.4726'),
    (9,9,'.101','.4731','.261','.4728'),
    (10,10,'.109','.4734','.266','.473'),
    (11,11,'.112','.4735','.2695','.4732'),
    (12,15,'.12','.474','.2752','.4736'),
    (16,17,'.12','.4751','.282','.4745'),
    (18,None,'.12','.4751','.2831','.475'),
)
LEFT,RIGHT = F('.525063'), F(4,7)


def kap(b):
    return (7*b-2)**2/56


def q(b):
    return 2*b-1-kap(b)


def f(t):
    return t/(1-2*t)


def coeff(fn, a, b):
    """Coefficients of (1+w)^3 fn((a+bw)/(1+w)) for a cubic fn."""
    l,r = fn(a),fn(b)
    A = 27*fn((2*a+b)/3)-8*l-r
    B = 27*fn((a+2*b)/3)-l-8*r
    return l,(2*A-B)/6,(2*B-A)/6,r


def direct(n, m, z, x):
    e = F(1,n)
    assert 0<z<=F('.284') and F('.47')<x<F('.48')
    assert (F(15,8)-m*z)/(6-m)>F('.32')
    assert -1+1/(1-2*z)**2-2*f(x)<0
    def pair(v):
        A = m*z+(6-m)*v
        S = m*f(z)+(6-m)*f(v)
        B = (A+2*x-2)/(1-2*x)-2*v*f(v)/x
        return (1-2*v)*(4-A-4*e+(1-2*e)*S-2*(A-2+e)*B)
    @lru_cache(None)
    def single(y,v):
        A = m*z+(3-m)*y+3*v
        S = m*f(z)+(3-m)*f(y)+3*f(v)
        B = f(x)+(A+x-2)/(1-2*v)
        return (1-2*y)*(1-2*v)*(4-A-4*e+(1-2*e)*S-2*(A-2+e)*B)
    vs = [F(s) for s in ('.32','.422')]+[x]
    ys = [F(s) for s in ('0','.445')]+[x]
    p,s = [],[]
    for l,r in zip(vs,vs[1:]):
        p.extend(coeff(pair,l,r))
        for a,b in zip(ys,ys[1:]):
            @lru_cache(None)
            def first(v):
                return coeff(lambda y:single(y,v),a,b)
            for k in range(4):
                s.extend(coeff(lambda v:first(v)[k],l,r))
    assert min(p)>0 and min(s)>0,(n,m,float(min(p)),float(min(s)))
    print('PASS n',n,'m',m,'pair and single coefficients',len(p),len(s),
          'floor of 10^6 times minima',min(p)*10**6//1,min(s)*10**6//1)
    return len(p)+len(s)

def cap(b,e,A):
    return (1-b)/(2*(1-b)+kap(b)*(1-A*e))


def C0(b):
    return 3*(7*b-2)/(10-7*b)


def limits():
    assert q(LEFT)<0 and q(RIGHT)==RIGHT/8 and 2-(7*RIGHT-2)/4>F(1,8)
    # Identities for the two slopes. After clearing denominators the
    # determinants have degree <=4, and the C0 identity degree <=5.
    for b in (LEFT,RIGHT,F('.53'),F('.54'),F('.55'),F('.56')):
        a,c,m,p = 2*b-kap(b),5/(21*b),3*b/2,3*b
        R = F(4,7)*c-a*c*c-F(1,21)
        H = F(2,7)-a*c+m*(c-F(1,6))
        J = F(2,7)-a*c+p*(c-F(1,3))
        assert R==(7*b-10)**2/(24696*b*b)
        assert R*(2*m-a)==H*H
        assert R*(2*p-a)-J*J==-(245*b*b-252*b+60)/392
        assert 6*((m+p-a)*R-H*J)==7*m*p*R*C0(b)
        assert 0<C0(b)<=1 and 245*b*b-252*b+60<0
    for n,N,*boxes in ROWS[:-1]:
        for budget in range(n,N+1):
            e = F(1,budget)
            l,r = LEFT,RIGHT
            for _ in range(24):
                b = (l+r)/2
                if q(b)<b*e:
                    l = b
                else:
                    r = b
            assert q(l)<e*l and q(r)>=e*r
            c = cap(l,e,3)
            Y = 21*r*c-5
            assert 0<Y<1
            X = (1-Y)/(1-C0(l)*Y)
            for m in (1,2):
                z,x = map(F,boxes[2*m-2:2*m])
                Z = (5-4*X/m)/(21*l)
                assert 0<Z<z,(budget,m,'z',float(Z))
                assert cap(l,e,m*z+(6-m)*c)<x,(budget,m,'x',float(cap(l,e,m*z+(6-m)*c)))
    print('PASS slopes, determinants and boxes for n=8..17')
    # n>=18. For the cap quartic substitute b=(l+r*w)/(1+w).
    # Compute coefficients by multiplying the two quadratic factors.
    l,r,c = LEFT,F('.5444'),F('.475')
    assert q(r)>r/18
    def mul(a,b):
        out = [F(0)]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                out[i+j] += x*y
        return out
    D = [1,1]
    B = [l,r]
    J = [7*l-2,7*r-2]
    K = [u/56 for u in mul(J,J)]
    Q = [a-b for a,b in zip(mul([2*l-1,2*r-1],D),K)]
    T = [c*(a-b)+d for a,b,d in zip(mul(D,D),Q,mul([l-1,r-1],D))]
    cap4 = [x-3*c*y for x,y in zip(mul(mul(B,D),T),mul(K,Q))]
    assert min(cap4)>0
    assert 0<21*l*c-5 and 21*r*c-5<1
    for m in (1,2):
        z,x = map(F,ROWS[-1][2*m:2*m+2])
        assert c<=x
        def cubic(b):
            Y = 21*b*c-5
            return 4*(1-Y)*(10-7*b)/m-(5-21*b*z)*(10-7*b-3*(7*b-2)*Y)
        v = coeff(cubic,l,r)
        assert min(v)>0,(m,v)
    print('PASS n>=18 cap quartic and both cubics')

def examples():
    """Exercise the nonzero triple, including two tied maxima, on all labels."""
    from itertools import combinations
    n,e = 8,F(1,8)
    for count in (1,2):
        t = [F('.24')]*2+[F('.44')]*(5-count)+[F('.471')]*count
        a,x = sum(t),t[-1]
        A = a-x
        S = sum(map(f,t[:-1]))
        D = A+(2*A-3)*S
        g = (D+2*A-4)/((2-e)*D-2*e*A)
        h = ((2-e)*g-1)/2
        W = (a+x-2)/(1-2*x)-(4-A-4*e+(1-2*e)*S)/(2*(A-2+e))
        R = h*x*W
        assert 0<g<RIGHT and R>0
        law = {(4,5,6):R}
        for i,j in combinations(range(7),2):
            law[i,j] = h*(t[i]*f(t[j])+t[j]*f(t[i]))-(R if i>=4 else 0)
        for i,y in enumerate(t):
            p = h*y*((a-2)*(1/(1-2*x)-1/(1-2*y))-W)
            law[(i,)] = p+(R if i>=4 else 0)
        assert sum(law.values())==1 and min(law.values())>=0
        assert all(law[(i,)]==0 for i in range(7-count,7))
        target = t+[n-a]
        atoms = []
        for K,p in law.items():
            k = [int(i in K) for i in range(7)]+[n-len(K)]
            assert sum(k)==n and min(k)>=0
            atoms.append((p,[a-b for a,b in zip(k,target)]))
        for i,u in enumerate(target):
            for j,v in enumerate(target):
                M = sum(p*y[i]*y[j] for p,y in atoms)
                assert M==g*(int(i==j)*u-e*u*v)
    print('PASS 2 explicit laws including a tie, all 128 centered moments')


def inventory():
    keys = {f'n{n}_d7' for n in range(8,12)}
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



def run():
    total = 0
    for n,N,*boxes in ROWS:
        for m in (1,2):
            z,x = map(F,boxes[2*m-2:2*m])
            total += direct(n,m,z,x)
    print('PASS total coefficients',total)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    p = argparse.ArgumentParser()
    p.add_argument('--inventory',action='store_true')
    args = p.parse_args()
    limits()
    run()
    examples()
    if args.inventory:
        inventory()
