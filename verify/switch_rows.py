"""Row proof at a switch. Only the generator imports numerical packages."""
from fractions import Fraction as F
from collections import Counter, defaultdict
from itertools import combinations_with_replacement as multi
from functools import lru_cache
from pathlib import Path
import gzip
import json
import math
import sys
import time
import rows
import coupled_layers
from certificate import path
from verify_tail94 import hull

# d, n0 -> n1, j, common p, cap, knots, bridge endpoints, nested knots.
# Numbers in the last six fields (except p) have a common scale of 10000.
TABLE={
    (18,16):(25,3,3,4224,(2260,2660,2770),2040,2761,(2260,2660,2690,2770)),
    (18,26):(67,3,3,4224,(2210,2380,2720,2800),2106,2808,(2210,2380,2720,2800)),
    (18,68):(0,2,3,4224,(2210,2300,2740,2800),2121,2857,(2210,2300,2740,2800)),
}


def fp(x):return F(x,10000)


def setup(d,n):
    end,j,p,cap,outer,left,right,inside=TABLE[d,n]
    assert n>=p+1 and j in (p-1,p)
    args=rows.fit(d,j,n,end,fp(cap),tuple(map(fp,outer)),1)
    # The original row test also checks the cap and splitting conditions.
    nchecks=rows.check_parameters(*args)
    name,_,_,_,_,bs,g,_=args
    assert len(bs)==2
    lo,hi=bs
    q0,q1=rows.interval(d,j,n,end,10)
    assert lo<=q0<q1<=hi
    assert q0<=(rows.lim_bounds(d,j)[0] if not end else rows.root_bounds(d,end,j)[0])
    assert q1>=rows.root_bounds(d,n,j)[1]
    assert rows.slope(d,j,q1)<1
    assert rows.wval(d,j,q0)*(end or 1)<=(q0 if end else 0)
    assert rows.wval(d,j,q1)*n>=q1
    assert q0>F(n,2*n-1)
    x,y=fp(left),fp(right)
    check=coupled_layers.interval_box(d,p,j,q0,q1,x,y)
    def floor(t):return fp(int(t*10000))
    def ceil(t):return fp(-int(-t*10000//1))
    def knot(k,b):return F(k*(d-k),d*(d-1))/b
    A=ceil(knot(p-1,lo))
    L=floor(knot(p,hi))
    H=ceil(knot(p,lo))
    Z=floor(knot(p+1,hi))
    assert 0<A<x<L<=H<y<Z<g[-1]
    inner=(A,)+tuple(map(fp,inside))+(Z,)
    assert all(a<b for a,b in zip(inner,inner[1:]))
    assert all(z in inner for z in g if A<z<Z)
    for t,f in hull(inner):
        assert 0<=t<=g[-1] and f<=t/(1-2*g[-1])
        assert all(f>=(t-2*z*z)/(1-2*z)**2 for z in g)
    return 'switch'+name[3:],rows.poly(d,j,bs),g,inner,(x,L,H,y),nchecks,check


def inside_profiles(d,g,cuts):
    """The two faces at actual endpoints are included in the outside proof."""
    x,L,H,y=cuts
    base=hull(g)[1:-1]
    marks=set()
    for a,c in [(x,L),(H,y)]:
        low=hull([t for t in g if t<a]+[a])[1:]
        high=hull([c]+[t for t in g if t>c])[:-1]
        marks.update((u,v)for u in low for v in high)
    # Use small identifiers while removing overlaps of the two regions.
    alphabet=sorted(set(base)|{u for pair in marks for u in pair})
    assert len(alphabet)<256
    ids=tuple(alphabet.index(z) for z in base)
    pairs=sorted((alphabet.index(u),alphabet.index(v)) for u,v in marks)
    seen=set()
    for rest in multi(ids,d-2):
        for i,k in pairs:
            key=bytes(sorted(rest+(i,k)))
            if key not in seen:
                seen.add(key)
                yield tuple(alphabet[z] for z in key)


def groups(d,g,h,cuts):
    """All multisets, with equivalent group sizes kept together."""
    values=sorted(set(hull(g))|set(hull(h)))
    index={v:i for i,v in enumerate(values)}
    def label(v):
        if v not in index:
            index[v]=len(values)
            values.append(v)
        return index[v]
    patterns=defaultdict(list)
    def add(seq):
        count=0
        for profile in seq:
            items=sorted(Counter(map(label,profile)).items(),key=lambda p:(-p[1],p[0]))
            k=tuple(q for i,q in items)
            patterns[k].append(bytes(i for i,q in items))
            count+=1
        return count
    outer=add(rows.profiles(d,g,(h[0],h[-1])))
    inner=add(inside_profiles(d,h,cuts))
    return values,patterns,outer,inner


def table(values,params):
    Y=[]
    for b,k in params:
        means=[b*t+k*(f-t)/2 for t,f in values]
        pairs=[k*(x*w+z*y)/2 for x,z in values for y,w in values]
        denominator=math.lcm(*(q.denominator for q in means+pairs))
        Y.append((denominator,[int(v*denominator) for v in means],
                  [int(v*denominator) for v in pairs]))
    return Y


def build_rhs(k,q,grid_size,Y):
    offsets=[(i,j,x*(k[j]-(i==j))) for i,x in enumerate(k)
             for j in range(i,len(k)) if i!=j or x>1]
    for cols in q:
        loc=[(cols[i]*grid_size+cols[j],weight) for i,j,weight in offsets]
        for den,means,pairs in Y:
            y=[den]+[means[i]*h for i,h in zip(cols,k)]
            y.extend(pairs[j]*w for j,w in loc)
            yield y


def check(A,y,line):
    den,pairs=json.loads(line)
    assert type(den)==int and den>0 and pairs
    assert all(type(i)==type(w)==int and 0<=i<len(A[0]) and w>0 for i,w in pairs)
    assert len(y)==len(A)
    for row,v in zip(A,y):
        assert sum(row[i]*w for i,w in pairs)*y[0]==v*den
    return len(pairs)


def run(d,n,mode='check'):
    if not __debug__:raise RuntimeError('Run without -O')
    key,P,g,h,cuts,N,B=setup(d,n)
    print('begin',key,mode,'checks',N,B,'inner',h[0],h[-1],cuts,flush=True)
    values,patterns,outer,inner=groups(d,g,h,cuts)
    Y=table(values,P)
    print(key,'outer',outer,'inner',inner,'required',(outer+inner)*len(P),
          'shapes',len(patterns),flush=True)
    if mode=='plan':return
    def systems():
        for k,profiles in sorted(patterns.items(),reverse=True):
            A=rows.matrix(k,min(n,d))
            yield k,A,build_rhs(k,profiles,len(values),Y)
    if mode=='build':
        from resume import write
        from fast_basis import LinearSystem
        def generate(seq):
            for k,A,ys in systems():
                solver=None
                for i,y in enumerate(ys):
                    line=next(seq,None)
                    if not line:
                        if solver is None:solver=LinearSystem(A)
                        line=solver.solve(y)
                        if not line:
                            c=patterns[k][i//len(Y)]
                            raise ArithmeticError((key,k,[values[t]for t in c],P[i%len(Y)]))
                    yield line
                del solver
        return write(key,generate,lambda:run(d,n))
    if mode!='check':raise ValueError(mode)
    total=hits=0
    with gzip.open(path(key),'rb') as f:
        for k,A,ys in systems():
            for y in ys:
                hits+=check(A,y,f.readline())
                total+=1
        assert not f.read()
    assert total==(outer+inner)*len(P)
    print('PASS',key,'laws',total,'atoms',hits,flush=True)
    return total


if __name__=='__main__':
    for spec in sys.argv[2:]:
        d,n=map(int,spec.split('/'))
        run(d,n,sys.argv[1])
