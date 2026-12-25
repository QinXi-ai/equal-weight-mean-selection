"""Standalone rational verification for C(d,3), 1 <= d <= 9.

Run with python -B universal_base3_verify.py.  Uses only the standard
library.  The compressed file lists actual group counts and positive
integer weights, without column indices, basis data or slack columns.
See universal_base3_proof_ZH.md for the dimension-free arguments.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement as multi
from pathlib import Path
import gzip
import json

ART=Path(__file__).resolve().parent/'laws'/'universal_base3_coefficients.jsonl.gz'
Z,O=F(0),F(1)
D=5


def settings(d):
    assert 3<=d<=9
    b={3:F(3,5),4:F(77,125),5:F(129,200)}.get(d,F(d-2,d))
    t=(1-b)/(1-b/3)
    inner={4:(F(41,100),F(12,25)),5:(F(5,16),F(9,20)),
           6:(F(1,4),F(2,5))}.get(d)
    grid={3:(),4:(F(21,50),F(9,20)),5:(F(39,100),),
          6:(F(1,4),F(1,3))}.get(d,(2*t/3,))
    assert b>=F(d-2,d) and (d+1)*t<=3
    if inner:
        a,c={4:(F(6162,10000),F(6163,10000)),
             5:(F(6450,10000),F(6451,10000)),6:(F(2,3),F(2,3))}[d]
        u,v,w={4:(11,13,12),5:(16,40,15),6:(2,0,3)}[d]
        assert u-w*a>=0 and (u-w*a)**2>=v
        assert u-w*c<=0 or (u-w*c)**2<=v
        low,high=inner
        assert F(3,5)<b<=a<=c<1
        assert 0<low<high<t<F(1,2)
        assert a*low>=F(1,d) and c*high<=F(2*(d-2),d*(d-1))
        lo,hi=2/(d*c+2),2/(d*a+2)
        assert low<lo<=hi<high and F(3,2)<d*lo<=d*hi<3
        for q in (a,c):
            poly=(d*q-2)**2-2*d*(d-3)*(F(5,3)*q-1)
            assert poly>=0 if q==a else poly<=0
    return b,(Z,)+grid+(t,),inner


def hull(g):
    a,c=g[0],g[-1]
    assert 0<=a<c<F(1,2)
    out=[(a,a/(1-2*a))]
    for l,h in zip(g,g[1:]):
        assert l<h
        t=(l+h-4*l*h)/(2*(1-l-h))
        f=(l+h)/(2*(1-l-h))
        assert l<t<h and all(f*(1-2*x)**2==t-2*x*x for x in (l,h))
        out.append((t,f))
    out.append((c,c/(1-2*c)))
    return out


def profiles(d):
    b,g,inside=settings(d)
    if d==3:
        assert g==(Z,F(1,2)) and 2*b==1+b/3
        for H in range(1,5):
            for k in range(5-H):
                for r in multi(range(D+1),H):
                    if sum(r)==D:
                        yield 'scalar',b,((F(1,2),Z),)*k,r
        return
    assert 2*b>1+b/3
    pts=hull(g)[1:]
    assert pts[0][0]==pts[0][1]>0
    if inside:
        l,h=inside
        left=hull([v for v in g if v<l]+[l])[1:]
        right=hull([h]+[v for v in g if v>h])
        assert left[0][0]==left[0][1]>0 and pts[-1] in right
        one={tuple(sorted(rest+(v,))) for rest in multi(pts,d-1) for v in left+right}
    else:one=set(multi(pts,d))
    for prof in sorted(one):yield 'one',b,prof,(D,)
    for H in range(2,d+2):
        for prof in multi(pts[:-1],d+1-H):
            # A single surviving index reduces to a certified right face.
            assert prof+(pts[-1],)*(H-1) in one
            for h in range(2,min(D,H)+1):
                for r in multi(range(1,D+1),h):
                    if sum(r)==D:
                        yield 'multi',b,prof+(pts[-1],)*(H-h),r


def signature(d,prof,r):
    return [d,[[t.numerator,t.denominator,f.numerator,f.denominator] for t,f in prof],list(r)]


def groups(prof,r):
    names=[('L',v) for v in prof]+[('H',i) for i in r]
    return [tuple(j for j,x in enumerate(names) if x==name) for name in dict.fromkeys(names)]


def raw(b,prof,w):
    """Complete raw moments in label coordinates. w lies on a simplex."""
    t=(1-b)/(1-b/3)
    kap=2*b-1-b/3
    m=len(prof)+len(w)
    x=[v[0] for v in prof]
    z=[kap*v[1] for v in prof]
    X=3-len(w)*t-sum(x)
    Y=3-b-len(w)*(1-b)-sum(z)
    x.extend(t+X*p for p in w)
    z.extend(1-b+Y*p for p in w)
    assert sum(x)==3 and sum(z)==3-b
    mu=[((1+b/3)*u+v)/2 for u,v in zip(x,z)]
    U=[[(x[i]*z[j]+z[i]*x[j])/2 for j in range(m)] for i in range(m)]
    for i in range(m):U[i][i]+=b*x[i]
    for i in range(len(prof)):
        gap=U[i][i]-mu[i]
        assert gap==x[i]*z[i]+(kap*x[i]-z[i])/2
        vec={i:O}
        vec.update({len(prof)+j:-p for j,p in enumerate(w) if p})
        for j,p in vec.items():
            for h,q in vec.items():U[j][h]-=gap*p*q
    assert all(sum(row)==3*u for row,u in zip(U,mu))
    assert all(U[i][i]==mu[i] for i in range(len(prof)))
    return tuple(mu)+tuple(v for row in U for v in row)


def polar(b,prof,r):
    """Polarize by averaging over two different slots of a degree-five word."""
    assert sum(r)==D
    h=len(r)
    word=[j for j,v in enumerate(r) for _ in range(v)]
    @lru_cache(None)
    def at(i,j):
        return raw(b,prof,tuple(F((i==k)+(j==k),2) for k in range(h)))
    values=[]
    for a,i in enumerate(word):
        for j in word[a+1:]:
            values.append(tuple(4*x-y-z for x,y,z in zip(at(i,j),at(i,i),at(j,j))))
    data=[sum(row)/(D*(D-1)) for row in zip(*values)]
    m=len(prof)+h
    mu=data[:m]
    U=[data[(1+i)*m:(2+i)*m] for i in range(m)]
    assert len(data)==m*(m+1) and sum(mu)==3
    assert all(sum(row)==3*v for row,v in zip(U,mu))
    return mu,U


def check(b,prof,r,den,atoms):
    blocks=groups(prof,r)
    cnt=len(blocks)
    assert type(den)==int and den>0
    assert type(atoms)==list and atoms
    assert len({tuple(a[:-1]) for a in atoms})==len(atoms)
    for a in atoms:
        assert len(a)==cnt+1 and all(type(v)==int for v in a)
        assert sum(a[:-1])==3 and min(a[:-1])>=0 and a[-1]>0
        for j,ids in enumerate(blocks):
            if ids[0]<len(prof):assert a[j]<=len(ids)
    assert sum(a[-1] for a in atoms)==den
    mu,U=polar(b,prof,r)
    for i,I in enumerate(blocks):
        mean=sum(mu[j] for j in I)
        assert sum(a[i]*a[-1] for a in atoms)==den*mean
        for k,J in enumerate(blocks):
            unit=sum(U[j][t] for j in I for t in J)
            assert sum(a[i]*a[k]*a[-1] for a in atoms)==den*unit
        diag=sum(U[j][j] for j in I)
        if I[0]<len(prof):assert diag==mean
        else:
            def even(t):
                q,v=divmod(t,len(I))
                return (len(I)-v)*q*q+v*(q+1)**2
            assert sum(even(a[i])*a[-1] for a in atoms)<=den*diag
            assert den*diag<=sum(a[i]**2*a[-1] for a in atoms)
    return len(atoms)


def replay():
    if not __debug__:raise RuntimeError('Use Python without -O')
    total=entries=0
    with gzip.open(ART,'rt',encoding='ascii') as f:
        for d in range(3,10):
            stats=Counter()
            for tag,b,prof,r in profiles(d):
                sig,den,atoms=json.loads(next(f))
                assert sig==signature(d,prof,r)
                entries+=check(b,prof,r,den,atoms)
                stats[tag]+=1
            total+=sum(stats.values())
            print('PASS d',d,dict(stats),'laws',sum(stats.values()),flush=True)
        assert not f.read()
    print('PASS all small dimensions d=1..9 laws',total,'positive group atoms',entries)
    print('file',ART.name,'bytes',ART.stat().st_size,'sha256',sha256(ART.read_bytes()).hexdigest())


if __name__=='__main__':replay()
