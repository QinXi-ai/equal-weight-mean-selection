"""Multi-high-label certificates. Exact replay does not import an LP solver.

A direct record is [denominator, [low counts..., a1,a2,c1,c2,q1,q2,weight], ...].
Triples are stored literally as fractions. A single degree followed by the
full Bernstein expansion (including its vertex) is also accepted.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import gzip
import json
from time import perf_counter
import nested,graded,high_slots as hs
from certificate import path,hull,required
from sparse_replay import IntegerTarget,clear


def profile(v):
    z=Counter(v)
    nodes=tuple(sorted(z,key=lambda x:-z[x]))
    return nodes,tuple(z[x]for x in nodes)


def group(n,d):
    if (n,d) in graded.REG or (n,d) in graded.EDGES:
        _,a,_,b,g=next(graded.groups(n,d))
        assert a==2
    else:_,b,g,_=nested.specs(n,d)
    return f'slots{n}_d{d}',2,d+1,b,g


def keys(n,d):
    key,_,_,_,g=group(n,d)
    if (n,d) in graded.REG:
        # The original one-active certificate includes the whole regular grid.
        return (graded.regular_spec(n,d)[0],key)
    base,b,edge,boxes=nested.specs(n,d)
    assert edge==g
    parts=['level'+str(j)for j in range(len(boxes))]
    if not set(g)<=set(boxes[0][0]):parts.insert(0,'outer')
    return tuple(base+'_'+v for v in parts)+(key,)


@lru_cache(50000)
def legal(H,R,a1,a2,c1,c2,q1,q2):
    assert H>=2 and R>=0 and min(a2,c2,q2)>0
    a,C,Q=F(a1,a2),F(c1,c2),F(q1,q2)
    assert 0<=a<=1 and C>=0 and Q>=0
    if H==2:assert C==0
    j=(H-1)*a
    if (Q==0 and j.denominator==1 and j<=R and
        (H==2 or (H-2)*C==a*(j-1))):return a,C,Q
    if H==2 and a==F(1,2) and Q==(R-1)**2 and R>=1:return a,C,Q
    assert (H==2 or (H-1)*C==a*(H*a-1))
    E=R-H*a
    assert E>=0
    if E.denominator==1 and Q==E*(E-1):return a,C,Q
    # Infer the subdivision from E and Q. No discovery grid is assumed.
    assert E*E>Q
    l=E/(E*E-Q)
    assert l.denominator==1 and l>=2 and (l*E).denominator==1
    assert F(1,H)<=a<=1-F(1,H) and l*abs(2*a-1)<=1
    return a,C,Q


def check(n,b,H,v,record):
    pts,k=profile(v)
    y=hs.target(n,b,H,pts,k)
    den,*items=record
    assert type(den)==int and den>0 and items
    # The nonintegral entries occur only in the last few rows.
    scale=hs.lcm(*(u for item in items for u in item[-6:-1:2]))
    acc=[0]*len(y)
    for item in items:
        assert len(item)==len(k)+7 and all(type(u)==int for u in item)
        r=item[:-7]
        w=item[-1]
        assert w>0 and all(0<=u<=s for u,s in zip(r,k)) and sum(r)<=n
        a,C,Q=legal(H,n-sum(r),*item[-7:-1])
        triple=tuple(z.numerator*(scale//z.denominator)for z in (a,C,Q))
        col=hs.column(H,k,r,triple)
        assert len(col)==len(acc)
        for j,z in enumerate(col):acc[j]+=w*z
    end=len(acc)-2-len(k)-(H>=3)
    for j,(s,u)in enumerate(zip(acc,y)):
        assert s*u.denominator==u.numerator*den*(1 if j<end else scale)
    return len(items)


def run(n,d,building=False):
    if not __debug__:raise RuntimeError('Run without -O')
    key,a,u,b,g=group(n,d)
    print('begin',key,'build'if building else 'check',g[1:-1],flush=True)
    codec=IntegerTarget(n,b,hull(g))
    def replay():
        direct=total=hits=0
        deg=Counter()
        with gzip.open(path(key),'rb')as f:
            for H,v in graded.patterns(d,a,u,g):
                rec=json.loads(f.readline())
                if type(rec)==list:
                    hits+=check(n,b,H,v,rec)
                    total+=1
                    direct+=1
                else:
                    D=rec
                    assert type(D)==int and 2<=D<=512
                    deg[D]+=1
                    for r,args in graded.problems(codec,H,v,D):
                        hits+=codec.check(args,f.readline())
                        total+=1
            assert not f.read()
        clear()
        print('PASS',key,'laws',total,'atoms',hits,'direct',direct,'Bernstein profiles',dict(deg),flush=True)
        return total
    if not building:return replay()
    from resume import write
    import slot_build as sb
    clock=perf_counter()
    sb.stats.clear()
    def gen(seq):
        for step,(H,v)in enumerate(graded.patterns(d,a,u,g)):
            q=next(seq,None)
            if q:
                D=json.loads(q)
                if type(D)==list:
                    yield q
                    continue
                assert type(D)==int and 2<=D<=512
                buf=[next(seq,None)]+[next(seq,None)for r in required(H,D)]
                if all(buf):
                    yield q
                    yield from buf
                    continue
            if step%250==0:
                print(key,step,'H',H,'seconds',round(perf_counter()-clock,2),sb.stats,flush=True)
            pts,k=profile(v)
            y=hs.target(n,b,H,pts,k)
            rec=sb.solve(n,H,k,y)
            if rec:
                check(n,b,H,v,rec)
                yield json.dumps(rec,separators=(',',':'))+'\n'
            else:
                yield from sb.backup(key,codec,H,v)
    return write(key,gen,replay)


def one(key):
    n,d=map(int,key[5:].split('_d'))
    assert group(n,d)[0]==key
    return run(n,d)


if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Run without -O')
    mode=sys.argv[1]
    assert mode in ('build','check','plan')
    for z in sys.argv[2:]:
        n,d=map(int,z.split('/'))
        if mode=='plan':
            key,a,u,b,g=group(n,d)
            print(keys(n,d),sum(1 for _ in graded.patterns(d,a,u,g)))
        else:run(n,d,mode=='build')
