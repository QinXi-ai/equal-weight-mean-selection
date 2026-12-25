"""Multiple high labels with progressively coarser tangent grids.

The entire true high weight simplex is covered at every H before reducing H.
A right endpoint can use the H+1 result, including all other virtual knots.
The file for each grid range includes both the vertex and all mixed weights.
"""
from fractions import Fraction as F
from collections import Counter
from itertools import combinations_with_replacement as multisets
import json,gzip,sys
from time import perf_counter
from certificate import data,required,path,one_active
from nested import specs,dec,hull
from sparse_replay import IntegerTarget,clear
import fast_low


def edge_chain(n,d,thresholds):
    first, *other=thresholds
    cuts=fast_low.nested.TABLE[n,d][1].split()
    if len(cuts)==3:
        second=[(first,cuts[0]+' '+cuts[2])]
        first=other.pop(0)
    else:second=[]
    which,stop=other
    return [(2,' '.join(cuts))]+second+[(first,cuts[which]),(stop,'')]


TRANSITIONS={
 11:[(11,-1,21),(12,-1,22),(12,-1,23),(13,-1,24),(14,-1,25),
     (14,-1,26),(14,-1,27),(15,0,28),(17,-1,29),(5,17,-1,30),(5,17,-1,31)],
 12:[(11,-1,21),(11,-1,22),(12,0,23),(12,0,24),(13,-1,25),
     (14,-1,26),(14,-1,27),(14,0,28),(15,-1,29),(16,-1,30),(16,-1,31),
     (16,0,32),(4,17,-1,33),(4,18,-1,34),(5,19,-1,35)]
}

# A list of (least number of high labels, low tangent interior grid).
# Entries prefixed by r are fractions of theta, all other knots absolute.
EDGES={
 (10,27):[(2,'204 241 267'),(3,'204 267'),(14,'267'),(21,'')],
 (10,28):[(2,'198 233 266'),(3,'198 266'),(15,'266'),(24,'')],
 (10,29):[(2,'2 238 263'),(3,'2 263'),(16,'263'),(25,'')],
 (10,30):[(2,'196 257'),(16,'257'),(26,'')],
 (10,31):[(2,'205 256'),(15,'205'),(26,'')],
 (10,32):[(2,'205 256'),(14,'205'),(26,'')],
 (10,47):[(2,'r7')],
 **{(n,d):edge_chain(n,d,thresholds) for n,chains in TRANSITIONS.items()
    for d,thresholds in enumerate(chains,23)},
 (11,34):[(2,'2007 2476'),(17,'2476'),(33,'')],
 (11,35):[(2,'196 259'),(18,'196'),(33,'')],
 (11,36):[(2,'193 257'),(16,'193'),(33,'')],
 (11,37):[(2,'19 254'),(15,'19'),(33,'')],
 (11,56):[(2,'r7')],
 (11,57):[(2,'r7')],
 (12,38):[(2,'188 226 25'),(7,'188 25'),(21,'25'),(36,'')],
 (12,39):[(2,'187 239'),(19,'239'),(36,'')],
 (12,40):[(2,'185 243'),(20,'185'),(36,'')],
 (12,41):[(2,'182 252'),(18,'182'),(36,'')],
 (12,42):[(2,'182 252'),(18,'182'),(36,'')],
 (12,61):[(2,'r7')],
 (12,62):[(2,'r7')],
 (12,63):[(2,'r7')],
}
REG={
 (10,30):'49 71 8',
 (10,31):'669 76',
 (10,32):'68 73',
 (10,33):'704',
 **{(10,d):'7' for d in range(34,47)},
 **{(10,d):'' for d in range(47,52)},
 (11,34):'61 75 8',
 (11,35):'647 769',
 (11,36):'665 744',
 (11,37):'375 722',
 (11,38):'697',
 **{(11,d):'7' for d in range(39,56)},
 **{(11,d):'' for d in range(56,61)},
 (12,38):'609 719 8',
 (12,39):'627 777',
 (12,40):'64 76',
 (12,41):'36 74',
 (12,42):'41 71',
 (12,43):'63',
 (12,44):'61',
 (12,45):'59',
 (12,46):'57',
 **{(12,d):'65' for d in range(47,61)},
 **{(12,d):'' for d in range(61,71)},
}
VERSIONS={(10,47,'h2'):'b'}


def regular_spec(n,d):
    b=F(d+1-n,d);T=F(n,d+1)
    grid=(F(0),)+tuple(T*v for v in dec(REG[n,d]))+(T,)
    data(d,n,b,grid)
    version=VERSIONS.get((n,d,'low'),'')
    return f'grad{n}_d{d}_low{version}',d,n,b,grid,None


def single_parts(n,d):
    """H=2 already covers any right face inside its low polygon."""
    _,b,edge,boxes=specs(n,d)
    outer=boxes[0][0]
    assert edge==next(groups(n,d))[-1] and outer[-1]==edge[-1]
    parts=['level'+str(i) for i in range(len(boxes))]
    if not set(edge)<=set(outer):
        parts.insert(0,'outer')
    else:
        for x,z in hull(outer):
            assert z<=x/(1-2*edge[-1])
            assert all(z>=(x-2*t*t)/(1-2*t)**2 for t in edge)
    return tuple(parts)


def single(n,d,building=False):
    if (n,d) in REG:
        key,_,_,b,grid,_=regular_spec(n,d)
        return fast_low.run(key,min(n,d),[(b,2*b-1-b/n)],
                            lambda:one_active(d,grid,positive=True),building)
    return fast_low.layers(n,d,building,single_parts(n,d))


def groups(n,d):
    if (n,d) in REG:
        b=F(d+1-n,d);T=F(n,d+1)
        sets=EDGES.get((n,d),[(2,'r'+REG[n,d])])
    else:
        _,b,g,_=specs(n,d)
        T=g[-1]
        sets=EDGES[n,d]
        assert dec(sets[0][1])==g[1:-1]
    assert sets[0][0]==2 and sets[-1][0]<=d+1
    prev=None
    for i,(a,s) in enumerate(sets):
        knots=tuple(T*x for x in dec(s[1:])) if s.startswith('r') else dec(s)
        g=(F(0),)+knots+(T,)
        data(d,n,b,g)
        if prev:assert set(g)<=set(prev)
        prev=g
        up=sets[i+1][0]-1 if i+1<len(sets)else d+1
        assert a<=up
        version=VERSIONS.get((n,d,f'h{a}'),'')
        yield f'grad{n}_d{d}_h{a}{version}',a,up,b,g


def keys(n,d):
    k=[p[0]for p in groups(n,d)]
    if (n,d) in REG:return tuple([regular_spec(n,d)[0]]+k)
    base=specs(n,d)[0]
    parts=[base+'_'+tag for tag in single_parts(n,d)]
    return tuple(parts+k)


def patterns(d,a,u,g):
    knots=hull(g)
    assert knots[1][0]==knots[1][1]and knots[-1][0]==g[-1]
    for H in range(u,a-1,-1):
        for v in multisets(knots[1:-1],d+1-H):yield H,v


def problems(codec,H,v,D):
    init=Counter(v)
    # A single positive index is just a vertex. Use degree 2 there.
    for r in [(2,)]:
        z=init.copy()
        z[codec.last]=H-1
        yield r,codec.args(z,r)
    for r in required(H,D):
        z=init.copy()
        if H>len(r):z[codec.last]=H-len(r)
        yield r,codec.args(z,r)


def run(n,d,group,building=False):
    if not __debug__:raise RuntimeError('Run without -O')
    key,a,u,b,g=group
    print('begin',key,a,u,'build' if building else 'check',g[1:-1],flush=True)
    codec=IntegerTarget(n,b,hull(g))
    def replay():
        total=hits=0
        deg=Counter()
        with gzip.open(path(key),'rb')as f:
            for H,v in patterns(d,a,u,g):
                D=json.loads(f.readline())
                assert type(D)==int and 2<=D<=512
                deg[D]+=1
                for r,args in problems(codec,H,v,D):
                    hits+=codec.check(args,f.readline())
                    total+=1
            assert not f.read()
        clear()
        print('PASS',key,'laws',total,'atoms',hits,'degrees',dict(deg),flush=True)
        return total
    if not building:return replay()
    from resume import write
    import local_build as loc
    from compact_build import suggest
    clock=perf_counter()
    def gen(seq):
        for step,(H,v)in enumerate(patterns(d,a,u,g)):
            q=next(seq,None)
            if q:
                D=json.loads(q)
                assert type(D)==int and 2<=D<=512
                buf=[next(seq,None)]+[next(seq,None)for r in required(H,D)]
                if all(buf):
                    yield q
                    yield from buf
                    continue
            if step%400==0:
                print(key,step,'H',H,'seconds',round(perf_counter()-clock,2),loc.stats,flush=True)
            D0=suggest(codec,H,Counter(v))
            vertex=None
            for D in range(D0,2*n+10):
                weights=[]
                for r,args in problems(codec,H,v,D):
                    if len(r)==1:
                        if vertex is None:vertex=loc.solve(codec,args)
                        if not vertex:raise ArithmeticError((key,H,v,'vertex'))
                        w=vertex
                    else:w=loc.solve(codec,args)
                    if not w:break
                    weights.append(w)
                else:
                    yield str(D)+'\n'
                    yield from weights
                    break
            else:raise ArithmeticError((key,H,v,D0,r))
    return write(key,gen,replay)


def cell(n,d,building=False,tag='all'):
    if not __debug__:raise RuntimeError('Run without -O')
    steps=list(groups(n,d))
    assert tag in ('all','low','high') or any(tag==t[0] for t in steps)
    total=0
    if tag in ('low','all'):total+=single(n,d,building)
    for grp in reversed(steps):
        if tag in ('all','high',grp[0]):total+=run(n,d,grp,building)
    return total


def one(key):
    n,d,tag=key[4:].split('_')
    n,d=int(n),int(d[1:])
    assert key in keys(n,d)
    return cell(n,d,False,'low' if tag.startswith('low') else key)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    mode=sys.argv[1]
    assert mode in ('build','check','plan')
    for z in sys.argv[2:]:
        n,d,*spec=z.split('/')
        n,d=int(n),int(d)
        if mode=='plan':
            print(keys(n,d))
            for name,a,u,b,g in groups(n,d):
                print(name,a,u,sum(1 for _ in patterns(d,a,u,g)),flush=True)
        else:cell(n,d,mode=='build',*spec)
