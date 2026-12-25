"""All budgets 4..11 from eight endpoint checks.

The proof checks below do not access any certificate weights. --inventory
separately reports the historical files made unnecessary by this bound.
"""
from pathlib import Path
import argparse
import json
import re
from finite_branch_review_audit import Poly

START = (10,14,18,22,26,30,34,39)
CUTS = (0,7,8,10)
BASE = Path(__file__).resolve().parent


def test_polynomial(n,d):
    m = d+1
    P = m-n
    assert m > 2*n and 8*P >= 5*d and 5*n*P >= 14*d
    # Multiply 3*b*(n-d*x)*(1-2*x)-5*d*x*(eta-u*x) by d*n.
    A = 6*P*d*n+5*d*(n-1)*m
    B = -3*P*n*(2*n+d)-5*d*(n-1)*n
    C = 3*P*n*n
    assert A>0 and 4*A*C>B*B
    a,r = Poly.var(0),Poly.var(1)
    Y,Z = n*a*r,n*a
    N = m*n-Y-(d-1)*Z
    R,T = m-2*Y,m-2*Z
    c = m*(n-1)
    D = d*n*N*R*T
    E = c*(n-Y)*N*T
    G = c*(n-Z)*N*R
    S = c*(Y*(n-Y)*T+(d-1)*Z*(n-Z)*R)
    W = Y*E**2+(d-1)*Z*G**2+S**2*N
    assert W == m*n*S*G+Y*(E+S)*(E-G)
    F = (3*P*D**2-5*n*d*E*S if n==4 else
         m*P*P*D**2-d*P*W-m*d*d*(E+S)**2)
    assert all(i<=6 and j<=4 and k==l==0 for i,j,k,l in F)
    return F,4*A*C-B*B


def coefficients(F,c,h):
    # a=(c+h*x)/(10*(1+x)), r=y/(1+y). Expand explicitly.
    x,y = Poly.var(0),Poly.var(1)
    Q = sum(v*(c+h*x)**i*(10+10*x)**(6-i)*y**j*(1+y)**(4-j)
            for (i,j,_,_),v in F.items())
    assert set(Q)=={(i,j,0,0) for i in range(7) for j in range(5)}
    assert min(Q.values())>0
    return len(Q),min(Q.values())


def verify():
    total = 0
    for n,d in enumerate(START,4):
        F,disc = test_polynomial(n,d)
        pieces = [coefficients(F,c,h) for c,h in zip(CUTS,CUTS[1:])]
        total += sum(q for q,_ in pieces)
        print('PASS n',n,'d >=',d,'quadratic margin',disc,
              'min coefficient',min(v for _,v in pieces))
    print('PASS all interval coefficients positive',total)


def inventory():
    # Only local replay receipts are read. The law files are not opened.
    s = json.loads((BASE/'baseline_plan1.json').read_bytes())
    cert = {}
    with (BASE/'shm_baseline_full1.jsonl').open(encoding='utf-8') as f:
        for line in f:
            obj = json.loads(line)
            if 'key' in obj:
                assert obj['key'] not in cert
                cert[obj['key']] = obj['data']
    assert len(cert)==len(s['size'])==1029
    buckets = []
    for n,d in enumerate(START,4):
        keys = s['groups']['column-'+str(n)]
        drop = set()
        for k in keys:
            m = re.fullmatch(r'(?:grad|n)'+str(n)+r'_d(\d+)(?:_.+)?',k)
            if (m and int(m.group(1))>=d) or k in (
                    'infinite4','reg4',f'n{n}_posinf',f'n{n}_inf'):
                drop.add(k)
        assert all(cert[k]['bytes']==s['size'][k] for k in drop)

        def count(k):
            q = cert[k]['laws']
            if q is not None:
                return q
            assert k in ('reg4','infinite4')
            return int(re.search(r'laws (\d+)',cert[k]['output'][-1])[1])

        row = len(drop),sum(s['size'][k] for k in drop),sum(count(k) for k in drop)
        print('HISTORICAL n',n,'files, bytes, laws',*row)
        buckets.append(row)
    total = tuple(map(sum,zip(*buckets)))
    print('HISTORICAL total files, bytes, laws',*total)
    assert total==(131,329829094,2953078)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    p = argparse.ArgumentParser()
    p.add_argument('--inventory',action='store_true')
    args = p.parse_args()
    verify()
    if args.inventory:
        inventory()
