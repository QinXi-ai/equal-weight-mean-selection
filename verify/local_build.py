"""Discover the same multi-anchor proofs with shifted, restricted atom boxes.

The moment target and the final numbering are never shifted on disk. Any
successful restricted solve is restored and checked using the original exact
integers. A failed restricted solve is inconclusive.
"""
import math, json, sys
from collections import Counter
from functools import lru_cache
import compact_build as comp
from sparse_replay import atom, choices, fields
from time import perf_counter

oldsolve=comp.solve
stats=Counter()


def bounds(n,k,l,y,factor,pad):
    h=k+l
    m=len(h)
    cuts,extra=fields(k,l)
    den=y[0]
    s=list(y[1:m+1])
    for t,(i,j)in enumerate(cuts):
        if i==j:s[i]+=y[1+m+t]
    lo=[];size=[]
    for i,g in enumerate(h):
        u=y[1+i]/den
        sigma=math.sqrt(max(0,s[i]/den-u*u))
        r=factor*sigma+pad
        step=1 if i<len(k) else g
        a=max(0,math.ceil(u-r))//step*step
        b=min(g if i<len(k) else n,math.floor(u+r))
        # Keep a nontrivial range including the neighboring integers.
        if b-a<2 and (i>=len(k) or g>1):
            b=min(g if i<len(k) else n,a+2)
            if b-a<2:a=max(0,(b-2)//step*step)
        if i<len(k) and g==1:a,b=0,1
        lo.append(a)
        size.append(b-a)
    return tuple(lo),tuple(size)


def reduce(n,k,l,y,shift,cap):
    m=len(k)+len(l)
    idx=tuple(sorted(range(len(k)),key=lambda i:-cap[i]))+tuple(
        sorted(range(len(k),m),key=lambda i:(-l[i-len(k)],-cap[i])))
    nn=n-sum(shift)
    caps=tuple(cap[i]for i in idx)
    kk=caps[:len(k)]
    ll=tuple(l[i-len(k)]for i in idx[len(k):])
    pairs,extra=fields(k,l)
    pair2,extra2=fields(kk,ll)
    assert len(pairs)==len(pair2)
    inv={p:m+1+t for t,p in enumerate(pairs)}
    z=[y[0]]+[y[1+i]-shift[i]*y[0]for i in idx]
    for u,v in pair2:
        i,j=idx[u],idx[v]
        a,b=shift[i],shift[j]
        t=y[inv[min(i,j),max(i,j)]]
        z.append(t-a*y[1+j]-b*y[1+i]+a*(b+(i==j))*y[0])
    for u in extra2:
        i=idx[u]
        t=y[m+1+len(pairs)+extra.index(i)]
        g=l[i-len(k)]
        a=shift[i]//g
        assert a*g==shift[i]
        z.append(t-2*a*y[1+i]+g*a*(a+1)*y[0])
    return idx,nn,kk,ll,caps,z


def restore(n,k,l,idx,sol,atoms,bases):
    den,w=json.loads(sol)
    old=k+(n,)*len(l)
    M=choices(old,n)[-1]
    extra=fields(k,l)[1]
    perm=[idx.index(i)for i in range(len(idx))]
    out=[]
    for j,v in w:
        if j<len(atoms):
            a=atoms[j]
            b=tuple(a[u]+t for u,t in zip(perm,bases))
            c=comp.rank(old,n,b)
            assert atom(old,n,c)==b
        else:
            c=M+extra.index(idx[len(k)+j-len(atoms)])
        out.append((c,v))
    return json.dumps((den,out),separators=(',',':'))+'\n'


# Keep more of the much smaller shifted systems and avoid retaining full
# systems from fallback attempts in the same cache.
small_system=lru_cache(96)(comp.system.__wrapped__)


def attempt(codec,args,factor,pad):
    k,l,y=args
    n=codec.n
    shift,cap=bounds(n,k,l,y,factor,pad)
    if any((a>1)!=(b>1)for a,b in zip(k,cap))or min(cap)<0:return None
    idx,nn,kk,ll,caps,z=reduce(n,k,l,y,shift,cap)
    if nn<1 or min(z)<0 or max(caps)<1:return None
    count=choices(caps,nn)[-1]
    if count==0 or count>7000:return None
    cell=small_system(nn,kk,ll,caps)
    if cell is None:return None
    model,pos,atoms=cell
    sol=model.solve([z[u]for u in pos])
    if not sol:return None
    val=restore(n,k,l,idx,sol,atoms,shift)
    codec.check(args,val)
    return val


def solve(codec,args):
    k,l,y=args
    cuts,extra=fields(k,l)
    for row,(i,j)in enumerate(cuts):
        if i!=j:continue
        v=y[1+i]//y[0]
        if y[1+len(k)+len(l)+row]<2*v*y[1+i]-v*(v+1)*y[0]:
            stats['exact reject']+=1
            return None
    if choices(k+(codec.n,)*len(l),codec.n)[-1]>225:
        for factor,pad in [(1.55,0.72),(2.15,0.98)]:
            sol=attempt(codec,args,factor,pad)
            if sol:
                stats[factor]+=1
                return sol
    sol=oldsolve(codec,args)
    stats['old pass' if sol else 'old fail']+=1
    return sol


def build(n,d):
    if not __debug__:raise RuntimeError('Run without -O')
    stats.clear();start=perf_counter()
    comp.solve=solve
    try:
        print('begin local',n,d,flush=True)
        ret=comp.build(n,d)
        print('stats',n,d,stats,small_system.cache_info(),'seconds',round(perf_counter()-start,2),flush=True)
        return ret
    finally:
        comp.solve=oldsolve
        small_system.cache_clear()


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    for item in sys.argv[1:]:
        n,d=map(int,item.split('/'))
        build(n,d)
