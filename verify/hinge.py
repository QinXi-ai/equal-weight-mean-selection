"""Two adjacent analytic intervals, a three-layer bridge, and a split at an interior knot.

Only the numerical discovery path imports an optimizer. See HINGE_ZH.md for the
coverage argument. The unbounded and the finite row intervals use the same code.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement as multi, product
from collections import Counter
import sys
import rows, nested, band, coupled_layers, fast_low
from verify_tail94 import hull, node

# End, j, p, cap, subdivisions, face, grid, strict exterior cuts, bridge, refinements
TABLE={
    (26,79):(81,4,4,3990,1,'201 24','201 221 24',
             ('14326 28908','16677 26718'),'1956 2447','207 233'),
    (26,82):(96,3,4,3990,1,'201 24','201 221 24',
             ('14321 2889','16639 26624','17366 2644'),'1959 2448','207 233'),
}


def setup(d,n):
    stop,j,p,cap,steps,edge,mesh,levels,bridge,refine=TABLE[d,n]
    assert j in (p-1,p) and p>=2 and 2*p+2<=d and p+1<=n and steps>=1
    args=rows.fit(d,j,n,stop,F(cap,10000),[],steps)
    rows.check_parameters(*args)
    label,_,_,_,_,bs,ends,_=args
    lo,hi=rows.interval(d,j,n,stop,10)
    assert bs[0]<=lo<hi<=bs[-1]
    assert lo<=(rows.root_bounds(d,stop,j)[0]if stop else rows.lim_bounds(d,j)[0])
    assert hi>=rows.root_bounds(d,n,j)[1]
    assert rows.wval(d,j,lo)*(stop or 1)<=(lo if stop else 0)
    assert rows.wval(d,j,hi)*n>=hi
    x,y=nested.dec(bridge)
    coupled_layers.interval_box(d,p,j,lo,hi,x,y)
    A,L=rows.central(d,p-1,bs)
    H,Z=rows.central(d,p,bs)
    assert 0<A<x<L<=H<y<Z<ends[-1]
    g=nested.dec(mesh)
    assert len(g)==3 and nested.ordered((A,)+g+(Z,))
    boundary=(ends[0],)+nested.dec(edge)+(ends[1],)
    assert nested.ordered(boundary)
    prev=boundary
    boxes=[]
    a,c=ends
    for l,r in [nested.dec(tag) for tag in levels]+[(A,Z)]:
        assert a<=l<r<=c and (a<l or r<c)
        cur=(a,)+g+(c,)
        band.included(cur,prev)
        boxes.append((cur,l,r))
        a,c=l,r
        prev=cur
    final=(A,)+g+(Z,)
    band.included(final,prev)
    u,v=nested.dec(refine)
    assert g[0]<u<g[1]<v<g[2]
    return ('hinge'+label[3:],rows.poly(d,j,bs),boundary,boxes,
            (final,x,L,H,y,u,v))


def inner(d,G,x,L,H,y,u,v):
    A,a,c,b,Z=G
    def grid(s,t,added=()):
        g=(s,)+tuple(sorted(z for z in G+tuple(added) if s<z<t))+(t,)
        assert nested.ordered(g)
        band.included(g,G)
        return g
    pairs=set()
    for l,r in ((x,L),(H,y)):
        pairs.update(product(hull(grid(A,l))[1:],hull(grid(r,Z))[:-1]))
    T=hull(G)[1:-1]
    assert len(T)==4
    left=hull(grid(A,c,(u,)))[1:-1]
    right=hull(grid(c,Z,(v,)))[1:-1]
    assert hull(grid(A,c))[1:-1]==T[:2] and hull(grid(c,Z))[1:-1]==T[2:]
    m=d-2
    assert m>=2
    def rests():
        for w in multi(T,m):
            if w[0] in T[:2] and w[-1] in T[2:]:
                yield 'mixed',w
        for side in (T[:2],T[2:]):
            for w in multi(side,m-1):
                yield 'center',(node(c),)+w
        for name,side in [('left',left),('right',right)]:
            for w in multi(side,m):
                yield name,w
    ids={}
    seen=set()
    pairs=sorted(pairs)
    for name,w in rests():
        for pair in pairs:
            row=w+pair
            tag=bytes(sorted(ids.setdefault(z,len(ids)) for z in row))
            if tag not in seen:
                seen.add(tag)
                yield name,tuple(sorted(row))


def run(d,n,mode='check'):
    if not __debug__:raise RuntimeError('Run without -O')
    assert mode in ('build','check','plan','screen')
    key,P,edge,boxes,tail=setup(d,n)
    def parts():
        for name,it in band.pieces(d,edge,boxes):
            for prof in it:yield name,prof
        yield from inner(d,*tail)
    print('begin',key,mode,'vertices',len(P),'tail',tail,flush=True)
    if mode in ('plan','screen'):
        counts=Counter()
        scales=[fast_low.Scale(*b) for b in P]
        margins={}
        for name,prof in parts():
            counts[name]+=1
            if mode=='screen':
                h=Counter(prof)
                k=tuple(h.values())
                for s in scales:
                    Y=s.rhs(k,tuple(h))
                    mean=sum(Y[1:1+len(k)])
                    mass=Y[0]
                    r=min(mean//mass,min(d,n)-1)
                    fac=sum((2 if i!=j else 1)*m for m,(i,j)in
                            zip(Y[1+len(k):],fast_low.fields(k,())[0]))
                    test=fac-2*r*mean+r*(r+1)*mass
                    assert test>=0,(name,prof,s.b,s.k,r,F(test,mass))
                    margins[name]=min(margins.get(name,F(100)),F(test,mass))
        print(key,counts,'laws',sum(counts.values())*len(P),
              'minimum integer projection margins',{k:float(v)for k,v in margins.items()},flush=True)
        return
    def profiles():
        for name,prof in parts():yield prof
    return fast_low.run(key,min(d,n),P,profiles,mode=='build')


def one(key):
    dim,data=key[5:].split('_n')
    d,n=int(dim),int(data.split('_')[0])
    assert setup(d,n)[0]==key
    return run(d,n)


if __name__=='__main__':
    for spec in sys.argv[2:]:
        d,n=map(int,spec.split('/'))
        run(d,n,sys.argv[1])
