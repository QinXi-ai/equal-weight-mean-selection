"""Independent checks of candidate averaging and the exact proof inventory."""
import csv
from fractions import Fraction as F
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, product
from math import comb
from pathlib import Path
import json
import projected_laws as pl
from projected_plan import TABLE
import high_slots
from universal import target, hull, node


def unit_map(n,b,H,points,m,part,fixed=False):
    # Preserve an individual coordinate for each distinct low point. Test
    # the grouped high diagonal separately, including any zero-weight group.
    N=len(points)
    T=(1-b)/(1-b/n)
    assert len(set(points))==len(points) and node(T) not in points
    zeros=H-len(part)
    prof=tuple(points)+(node(T),)*zeros
    k=(1,)*N+((zeros,) if zeros else ())
    h=tuple(Counter(part).values())
    # universal.target is the original unprojected rational system.
    _,truth,_=target(prof,part,b,n)
    expected=Counter()
    def decode(rhs,low,high,ids):
        assert len(ids)==len(low)+len(high)
        r=iter(rhs)
        out={():next(r)}
        for i in ids:out[(i,)]=next(r)
        for j,t in enumerate(ids):
            for l in range(j,len(ids)):
                if l==j and j<len(low) and low[j]==1:continue
                out[(t,ids[l])]=next(r)
        for j,v in enumerate(high):
            if v>1:out[(ids[j+len(low)],'diag')]=next(r)
        assert next(r,None) is None
        return out
    gold=decode(truth,k,h,list(range(len(k)+len(h))))
    count=0
    for group in combinations(range(N-int(fixed)),m-int(fixed)):
        ix=group+tuple(range(N-int(fixed),N))
        nodes=tuple(points[i] for i in ix)
        c=(1,)*m
        y=pl.coefficients(n,b,H,N,nodes,c,fixed)
        if H>1:
            if N==m:assert y==high_slots.target(n,b,H,nodes,c)
            low,high,rhs=pl.bernstein(n,b,H,c,y,part)
            assert low==c+k[N:] and high==h
            val=decode([F(i,rhs[0]) for i in rhs],low,high,
                       list(ix)+list(range(N,len(k)+len(h))))
        else:
            # Reconstruct the anchor as n minus all selected binary labels.
            it=iter(y)
            val={():next(it)}
            for i in ix:val[(i,)]=next(it)
            for i,j in combinations(ix,2):val[i,j]=next(it)
            assert next(it,None) is None
            val[N,]=n-sum(val[i,] for i in ix)
            for i in ix:
                val[i,N]=(n-1)*val[i,]-sum(val[min(i,j),max(i,j)] for j in ix if j!=i)
            val[N,N]=(n-1)*val[N,]-sum(val[i,N] for i in ix)
        assert val.keys()<=gold.keys() and all(v>=0 for v in val.values())
        expected.update(val)
        count+=1
    assert count==comb(N-int(fixed),m-int(fixed))
    assert expected.keys()==gold.keys()
    assert all(expected[i]==count*w for i,w in gold.items())
    return count,len(gold)


def algebra():
    totals=Counter()
    for N in [3,5,7]:
        for b,n in [(F(8,11),13),(F(70079003,10**8),13),(F(8,9),20)]:
            T=(1-b)/(1-b/n)
            pts=hull([T*i/N for i in range(N+1)])[1:-1]
            cases=[(1,(2,),False),(1,(2,),True),(2,(1,1),False),
                   (2,(2,1),False),(2,(3,),False),(3,(3,1),False),
                   (3,(2,2,1),False),(4,(1,1,1,1),False),(5,(2,1),False)]
            if N>=4:cases.append((1,(2,),2))
            for H,part,fix in cases:
                for m in sorted(set([N,max(2+int(fix),3,N-2),2+int(fix)])):
                    a,c=unit_map(n,b,H,pts,m,part,fix)
                    totals.update(tests=1,subsets=a,entries=c)
    print('PASS all-subset averages against universal.target',dict(totals),flush=True)


def inventory(name):
    # Same plan, no optimizer. Recompute all row keys, profile totals and
    # digests. For full verification of every weight run projected_laws check.
    records=json.loads(Path(name+'.json').read_text(encoding='utf8'))
    with Path(name+'.csv').open(newline='',encoding='utf8') as f:
        table=list(csv.DictReader(f))
    pairs=set()
    totals=Counter()
    for rec,entry in zip(records,table,strict=True):
        d,n=rec['d'],rec['n']
        assert (d,n) not in pairs
        pairs.add((d,n))
        b,rows=pl.plan(d,n,TABLE[d,n])
        assert str(b)==rec['b']
        assert entry=={t:str(v) for t,v in rec.items() if t!='rows'}
        counts=Counter()
        for row,line in zip(rows,rec['rows'],strict=True):
            key=pl.key_for(d,n,b,row)
            assert key==line['key']
            tag,H,m,points,mark=row
            assert comb(m+len(points)-1,m)==line['profiles']==sum(line['kinds'].values())
            f=pl.path(key)
            assert f.stat().st_size==line['size']
            h=sha256()
            with f.open('rb') as inp:
                for buf in iter(lambda:inp.read(2**20),b''):h.update(buf)
            assert h.hexdigest()==line['sha256']
            for k in ('profiles','size','laws','atoms'):counts[k]+=line[k]
        assert all(rec[f]==num for f,num in counts.items())
        assert [r[1] for r in rows if r[1]!=1]==list(range(d+1,1,-1))
        totals.update(counts)
        totals.update(files=len(rows))
    assert pairs
    print('PASS candidate inventory',name,sorted(pairs),dict(totals),flush=True)
    return pairs


if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Run without -O')
    algebra()
    for arg in sys.argv[1:]:inventory(arg)
