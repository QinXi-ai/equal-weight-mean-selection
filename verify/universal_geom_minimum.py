"""Certify a two-variable water bound with one retained minimum label."""
from collections import Counter
from csv import reader, writer
from fractions import Fraction as F
from math import comb, lcm
from pathlib import Path

from universal_geom_frontier import branch, choose
from universal_geom_min_guard import Guard
from universal_geom_centered import sqrt_floor


class Poly(dict):
    def __init__(self,value):
        if isinstance(value,dict):
            super().__init__(value)
        else:
            super().__init__({(0,0):F(value)})

    def __add__(self,other):
        ans=Poly(self)
        for i,c in Poly(other).items():
            ans[i]=ans.get(i,0)+c
        return ans

    __radd__=__add__

    def __sub__(self,other):
        return self+(-1)*other

    def __rsub__(self,other):
        return other+(-1)*self

    def __mul__(self,other):
        other=Poly(other)
        ans=Poly({})
        for (i,j),a in self.items():
            for (k,r),b in other.items():
                key=i+k,j+r
                ans[key]=ans.get(key,0)+a*b
        return ans

    __rmul__=__mul__

    def sq(self):
        return self*self

    def bernstein(self):
        p={(i,j):x for (i,j),x in self.items() if x}
        n,m=map(max,zip(*p))
        # Express monomials as degree-elevated Bernstein coefficients.
        q={(i,j):x/(comb(n,i)*comb(m,j)) for (i,j),x in p.items()}
        scale=lcm(*(x.denominator for x in q.values()))
        a=[[0]*(m+1) for i in range(n+1)]
        for (i,j),x in q.items():
            raw=int(x*scale)
            for k in range(i,n+1):
                z=raw*comb(k,i)
                for r in range(j,m+1):
                    a[k][r]+=z*comb(r,j)
        return tuple(tuple(row) for row in a)


def polys(g):
    b,n,d,theta=g.bb,g.n,g.d,g.theta
    e=1-b
    u=1-b/n
    t=Poly({(1,0):theta})
    y=Poly({(1,1):theta})
    N=n-y-(d-1)*t
    G=e-u*y
    J=e-u*t
    Y=1-2*y
    W=1-2*t
    D=N*Y*W
    L=N*G*W
    S=y*G*W+(d-1)*t*J*Y
    energy=(y*(G*W).sq()+(d-1)*t*(Y*J).sq())*N.sq()+N*S.sq()
    pos=(L+S).sq()
    neg=(L-S).sq()
    T=b*n
    assert T>=F(5,2)
    H=F(4,3)+F(19,2)/(T*sqrt_floor(sqrt_floor(T)))
    P=F(5,4)
    R=F(3,2)
    A=4*b*(b*D.sq()-(1+P/T)*energy)-H*pos-P*neg
    adaptive=A*(pos+R*(F(4,n)*energy+neg))-(5-P)*neg*pos
    base=b*(1-1/(2*T-1)**2)*(b*D.sq()-energy)-pos
    return adaptive,base


def split_row(row):
    n=len(row)-1
    l=[row[0]<<n]
    r=[row[-1]<<n]
    for i in range(n):
        row=tuple(x+y for x,y in zip(row,row[1:]))
        l.append(row[0]<<(n-i-1))
        r.append(row[-1]<<(n-i-1))
    return tuple(l),tuple(reversed(r))


def split(table,axis):
    if axis==0:
        lo,hi=split(tuple(zip(*table)),1)
        return tuple(zip(*lo)),tuple(zip(*hi))
    return tuple(zip(*(split_row(row) for row in table)))


def positive(rows,stats):
    stack=[(rows,0)]
    while stack:
        tables,depth=stack.pop()
        for index,a in enumerate(tables):
            if all(min(row)>=0 for row in a):
                stats['adaptive' if index==0 else 'base']+=1
                stats['maxdepth']=max(stats['maxdepth'],depth)
                break
        else:
            if depth>=40 or any(all(a[i][j]<0 for a in tables)
                                for i in (0,-1) for j in (0,-1)):
                return False
            # Bisect t twice as often as y/t.
            children=zip(*(split(a,int(depth%3==2)) for a in tables))
            stack.extend((x,depth+1) for x in children)
    return True


def guard(d,n,h):
    X=branch(d,n,h)
    if X is None:
        return None
    g=Guard(d,n,X)
    if not g.split or g.bb*n<F(5,2) or g.theta>=F(1,2):
        return None
    assert g.theta==(1-g.bb)/(1-g.bb/n) and (d+1)*g.theta<=n
    return g


def certify(g,stats):
    rows=tuple(p.bernstein() for p in polys(g))
    return positive(rows,stats)


def plausible(g):
    # This sampling shortcut is only used in discovery.
    b,d,n=float(g.bb),g.d,g.n
    theta=float(g.theta)
    T=b*n
    for i in (65,70,60,75,55,80):
        t=theta*i/100
        f=lambda x:(1-b-(1-b/n)*x)/(1-2*x)
        for v in (0,1,.25,.5,.75):
            y=v*t
            e=f(y)
            H=y*e+(d-1)*t*f(t)
            s=H/(n-y-(d-1)*t)
            E=y*e**2+(d-1)*t*f(t)**2+s*H
            vs=(4*E/n+(e-s)**2)/(s+e)**2
            c=1.25+3.75/(1+1.5*vs)
            val=(1+1.25/T)*E+((4/3+9.5/T**1.25)*(s+e)**2+c*(e-s)**2)/(4*b)
            if min(val,E+(s+e)**2/(b*(1-(2*T-1)**(-2))))>b+1e-9:
                return False
    return True


def candidates(lo,hi):
    with Path('remaining_v1.csv').open(encoding='ascii') as f:
        rows=reader(f)
        next(rows)
        for d,n,m in rows:
            d=int(d)
            if lo<=d<=hi:
                for k in range(int(n),int(m)+1):
                    h=choose(d,k)
                    yield d,k,0 if h>=k else h


def run(mode,path,lo=32,hi=999):
    rows=[]
    if mode=='find':
        source=candidates(lo,hi)
    else:
        assert mode=='check'
        with Path(path).open(encoding='ascii') as f:
            data=reader(f)
            assert next(data)==['d','n','h']
            source=[tuple(map(int,row)) for row in data]
    allstats=Counter()
    maxdepth=0
    for d,n,h in source:
        g=guard(d,n,h)
        stats=Counter()
        if g is not None and (mode=='check' or plausible(g)) and certify(g,stats):
            assert (d,n,h) not in rows
            rows.append((d,n,h))
            maxdepth=max(maxdepth,stats.pop('maxdepth'))
            allstats.update(stats)
        else:
            assert mode=='find',(d,n,h,stats)
    if mode=='find':
        with Path(path).open('x',newline='',encoding='ascii') as f:
            w=writer(f,lineterminator='\n')
            w.writerow(('d','n','h'))
            w.writerows(rows)
    assert len(rows)==len({(d,n) for d,n,h in rows})
    print('PASS',mode,'cells',len(rows),'dimensions',len({d for d,n,h in rows}),
          'leaves',dict(allstats),'max depth',maxdepth,flush=True)
    print('regular',sum(not h for d,n,h in rows),'adjacent',sum(h>0 for d,n,h in rows))
    print('sample',rows[:18],rows[-4:])


if __name__=='__main__':
    import sys
    if not __debug__:
        raise RuntimeError('Do not use -O')
    run(*sys.argv[1:3],*map(int,sys.argv[3:]))
