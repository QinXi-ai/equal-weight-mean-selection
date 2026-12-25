"""Faster certificate discovery. Writes the same atoms as nested.py.

Remove the linear equations implied by the budget, sort the group sizes to
reuse bases, and try a small set of columns first. Every output is verified
after the original indices have been restored. No solver response is a proof.
"""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from math import ceil
import json
import sys
import time
from sparse_replay import choices, atom, balanced, fields, IntegerTarget
from certificate import required, many_active, hull
from fast_basis import LinearSystem
from universal import sums_exact
from resume import write
import sparse_replay
import nested


def rank(caps,n,r):
    total=0
    for j,x in enumerate(r[:-1]):
        if x:total+=choices(caps[j:],n)[x-1]
        n-=x
    assert n==r[-1] and n<=caps[-1]
    return total


@lru_cache(32)
def system(n,k,l,cap):
    # Each atom in the old system has a sum equal to n. Omit the last
    # group in the means and pair rows. Its balancing row remains.
    h=k+l
    cuts,extra=fields(k,l)
    atoms=tuple(sums_exact(cap,n))
    if not atoms:return None
    A=[[1]*len(atoms)]
    pos=[0]
    for i in range(len(h)-1):
        pos.append(1+i)
        A.append([a[i]for a in atoms])
    for z,(i,j) in enumerate(cuts):
        if j==len(h)-1:continue
        pos.append(1+len(h)+z)
        A.append([a[i]*(a[j]-(i==j))for a in atoms])
    for z,i in enumerate(extra):
        pos.append(1+len(h)+len(cuts)+z)
        A.append([balanced(a[i],h[i]) for a in atoms])
    for i,row in enumerate(A):
        row.extend(int(i==len(A)-len(extra)+j)for j in range(len(extra)))
    return LinearSystem(A),pos,atoms


def permute(n,k,l,y):
    p=len(k)
    h=k+l
    perm=tuple(sorted(range(p),key=lambda i:-k[i]))+tuple(
        sorted(range(p,len(h)),key=lambda i:-h[i]))
    kk=tuple(h[i]for i in perm[:p])
    ll=tuple(h[i]for i in perm[p:])
    a,b=fields(k,l)
    c,d=fields(kk,ll)
    I={v:1+len(h)+j for j,v in enumerate(a)}
    z=[y[0]]+[y[1+i]for i in perm]
    z.extend(y[I[min(perm[i],perm[j]),max(perm[i],perm[j])]]for i,j in c)
    z.extend(y[1+len(h)+len(a)+b.index(perm[i])]for i in d)
    return perm,kk,ll,z


def recover(n,k,l,perm,sol,atoms):
    den,w=json.loads(sol)
    caps=k+(n,)*len(l)
    N=choices(caps,n)[-1]
    oldextra=fields(k,l)[1]
    idx=tuple(perm.index(j)for j in range(len(perm)))
    used=[]
    for u,v in w:
        if u<len(atoms):
            a=atoms[u]
            r=tuple(a[j]for j in idx)
            i=rank(caps,n,r)
            assert atom(caps,n,i)==r
        else:
            # The repeated high groups precede all singleton high groups.
            i=N+oldextra.index(perm[len(k)+u-len(atoms)])
        used.append((i,v))
    return json.dumps((den,used),separators=(',',':'))+'\n'


def solve(codec,args):
    n=codec.n
    k,l,y=args
    perm,kk,ll,z=permute(n,k,l,y)
    a,c=fields(kk,ll)
    h=kk+ll
    # Cheap exact rejection. The denominator and y are integers.
    for row,(i,j) in enumerate(a):
        if i!=j:continue
        v=z[1+i]//z[0]
        f=z[1+len(h)+row]
        if f<2*v*z[1+i]-v*(v+1)*z[0]:return None
    main=kk+(n,)*len(l)
    small=tuple(min(v,(2*v+4)//5+1) for v in kk)+(n,)*len(l)
    if choices(main,n)[-1]<=450:small=main
    for caps in dict.fromkeys([small,main]):
        cell=system(n,kk,ll,caps)
        if cell is None:continue
        model,pos,atoms=cell
        sol=model.solve([z[j]for j in pos])
        if sol:
            out=recover(n,k,l,perm,sol,atoms)
            codec.check(args,out)
            return out
    return None


def suggest(codec,H,initial):
    n=codec.n
    S=codec.S
    g=[(codec.pairs[v],c)for v,c in initial.items()]
    X=n*S-codec.th*H-sum(c*v[0] for v,c in g)
    Y=n*S-codec.b-codec.eta*H-sum(c*v[1] for v,c in g)
    Q=2*X*Y-sum(c*v[2]for v,c in g)
    return max(2,1+Q//(2*codec.b*(X+2*codec.th)))


def build(n,d):
    key,b,grid,_=nested.specs(n,d)
    name=key+'_multi'
    codec=IntegerTarget(n,b,hull(grid))
    start=time.perf_counter()
    def generate(seq):
        for step,(H,small) in enumerate(many_active(d,grid,True)):
            line=next(seq,None)
            if line:
                D=json.loads(line)
                assert type(D)==int and 2<=D<=512
                buf=[next(seq,None)for r in required(H,D)]
                if all(buf):
                    yield line
                    yield from buf
                    continue
            init=Counter(small)
            if step%200==0:
                print(name,step,'H',H,'time',round(time.perf_counter()-start,2),system.cache_info(),flush=True)
            degree=suggest(codec,H,init)
            for D in range(degree,2*n+9):
                buf=[]
                for r in required(H,D):
                    loc=init.copy()
                    if H>len(r):loc[codec.last]=H-len(r)
                    args=codec.args(loc,r)
                    w=solve(codec,args)
                    if not w:break
                    buf.append(w)
                else:
                    yield str(D)+'\n'
                    yield from buf
                    break
            else:raise ArithmeticError((name,H,small,r))
        system.cache_clear()
    return write(name,generate,lambda:sparse_replay.nested_multi(n,d))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    for item in sys.argv[1:]:
        n,d=map(int,item.split('/'))
        print('begin compact',n,d,flush=True)
        build(n,d)
