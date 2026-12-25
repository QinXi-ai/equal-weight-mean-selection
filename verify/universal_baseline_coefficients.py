"""Independent moment identities for the small-row/column reductions.

No law files are opened.  Ordered-pair polarization uses the complete
raw moments evaluated only at simplex vertices and edge midpoints.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb
import re
import scalar
import sparse_replay as sparse
import fast_low
import universal
import verify_lift94 as lift
import verify_tail94 as tail
import finite_rows
from universal_baseline_audit import inventory,segments,cell,points,curve,Z,O,HALF


def combine(weights,vectors):
    return tuple(sum(m*v for m,v in zip(weights,col)) for col in zip(*vectors))


def raw(n,b,prof,w):
    """Flatten E K and E KK^T, with the full correction before grouping."""
    assert sum(w)==1 and min(w)>=0
    low=len(prof)
    m=low+len(w)
    eta=1-b
    t=eta/(1-b/n)
    alpha=1+b/n
    k=2*b-alpha
    a=[x for x,f in prof]
    c=[f*k for x,f in prof]
    u=n-sum(a)-t*len(w)
    v=n-b-sum(c)-eta*len(w)
    a.extend(t+u*p for p in w)
    c.extend(eta+v*p for p in w)
    means=[(alpha*x+y)/2 for x,y in zip(a,c)]
    assert sum(means)==n
    matrix=[[(a[i]*c[j]+a[j]*c[i])/2 for j in range(m)] for i in range(m)]
    for i in range(m):matrix[i][i]+=b*a[i]
    for i in range(low):
        # Recover the necessary correction from the binary diagonal.
        diff=matrix[i][i]-means[i]
        x={i:O}
        x.update({low+j:-p for j,p in enumerate(w) if p})
        for j,p in x.items():
            for h,q in x.items():matrix[j][h]-=diff*p*q
    assert all(matrix[i][i]==means[i] for i in range(low))
    assert all(sum(row)==n*mu for row,mu in zip(matrix,means))
    return tuple(means)+tuple(x for row in matrix for x in row)


def polar(n,b,prof,r):
    """Without replacement, draw two distinct slots from the degree D."""
    H=len(r)
    D=sum(r)
    assert D>=2 and min(r)>=0
    values=[]
    weights=[]
    for i,p in enumerate(r):
        if not p:continue
        e=tuple(F(j==i) for j in range(H))
        y=raw(n,b,prof,e)
        values.append(y)
        weights.append(p*(2*p-D-1))
        for j in range(i):
            if not r[j]:continue
            v=tuple(HALF if s in (i,j) else Z for s in range(H))
            values.append(raw(n,b,prof,v))
            weights.append(4*p*r[j])
    assert sum(weights)==D*(D-1)
    return combine([F(w,D*(D-1)) for w in weights],values)


def aggregate(prof,r,vector):
    m=len(prof)+len(r)
    assert len(vector)==m*(m+1)
    def entry(i,j):return vector[m+i*m+j]
    groups={}
    for i,p in enumerate(prof):
        if p!=(0,0):groups.setdefault(('low',p),[]).append(i)
    for i,t in enumerate(r):
        groups.setdefault(('high',t),[]).append(len(prof)+i)
    labels=list(groups)
    sets=list(groups.values())
    result=[O]+[sum(vector[i] for i in ids) for ids in sets]
    for g,ids in enumerate(sets):
        for h in range(g,len(sets)):
            if g==h and labels[g][0]=='low' and len(ids)==1:continue
            a=sum(entry(i,j) for i in ids for j in sets[h])
            result.append(a-(g==h)*result[g+1])
    for label,ids in groups.items():
        if label[0]=='high' and len(ids)>1:
            result.append(sum(entry(i,i)-vector[i] for i in ids))
    return result


def zero(n,b,prof,w):
    # Transfer an intermediate tangent label after fixing the true w.
    assert prof[0][0]==prof[0][1]>0
    full=raw(n,b,prof,w)
    removed=raw(n,b,((Z,Z),)+prof[1:],w)
    v=(Z,)*len(prof)+w
    m=len(v)
    assert full[0]==b*prof[0][0]
    for i in range(m):
        assert removed[i]==(full[i]+v[i]*full[0] if i else 0)
        for j in range(m):
            k=m+i*m+j
            if not i*j:
                assert removed[k]==0
                continue
            expected=full[k]+v[i]*full[m+j]+v[j]*full[m+i*m]
            expected+=v[i]*v[j]*(full[m]-full[0])+(i==j)*v[i]*full[0]
            assert removed[k]==expected
    mid=(prof[0][0]/3,prof[0][1]/3)
    assert raw(n,b,(mid,)+prof[1:],w)==combine((F(1,3),F(2,3)),[full,removed])


def verify(n,b,prof,r,codec=None):
    y=aggregate(prof,r,polar(n,b,prof,r))
    if codec:
        k,h,z=codec.args(prof,r)
        assert len(z)==len(y) and all(c*z[0]==u for c,u in zip(y,z))
    return y


def scalar_test():
    count=0
    for n in range(4,12):
        b=F(n,2*n-1)
        for k,r,(_,right,_) in scalar.tasks(n):
            assert sum(r)==2*n-1 and k+len(r)<=4
            prof=((HALF,Z),)*k
            assert verify(n,b,prof,r)==right
            count+=1
        universal.basic.cache_clear()
    print('PASS all scalar right sides (including zero high indices)',count,flush=True)


def grid_test(missing):
    trials=Counter()
    for key in sorted(missing):
        if not re.fullmatch(r'n\d+_d\d+',key):continue
        n,d=map(int,key[1:].split('_d'))
        _,_,_,b,g,inner=cell(n,d)
        nodes=points(g)
        extras=[]
        if inner:
            l,h=inner
            extras=points(tuple(t for t in g if t<l)+(l,))
            extras+=points((h,)+tuple(t for t in g if t>h))
        codec=sparse.IntegerTarget(n,b,nodes+extras)
        def multiset(h):
            return tuple(sorted(nodes[(3*k+1)%len(nodes)] for k in range(d+1-h)))
        for r in ((2,),(1,2),(2,2,3),(1,1,1,1)):
            prof=multiset(len(r))
            verify(n,b,prof,r,codec)
            trials['polar']+=1
        # One prescribed slot can also lie outside the main endpoint set.
        for point in extras:
            prof=(point,)+multiset(2)
            verify(n,b,prof,(2,),codec)
            trials['exterior']+=1
        prof=(nodes[1],)+multiset(4)
        w=(F(2,7),F(4,7),F(1,7))
        zero(n,b,prof,w)
        trials['zero']+=1
        assert raw(n,b,prof,(Z,)+w)==raw(n,b,prof+(nodes[-1],),w)
        trials['right endpoint']+=1
        # For arbitrary w and a virtual point, alpha is held fixed.
        lo,hi=nodes[1],nodes[-1]
        mid=combine((F(3,5),F(2,5)),(lo,hi))
        def f(v):return raw(n,b,(v,)+prof[1:],w)
        assert f(mid)==combine((F(3,5),F(2,5)),[f(lo),f(hi)])
        trials['affine']+=1
        # Unordered slots with multiplicities have exact multinomial mass.
        # Degree three is a small complete check of the averaging identity.
        atoms=Counter()
        for a in product(range(3),repeat=3):
            r=tuple(a.count(i) for i in range(3))
            atoms[r]+=w[a[0]]*w[a[1]]*w[a[2]]
        assert sum(atoms.values())==1
        assert raw(n,b,prof,w)==combine(list(atoms.values()),[polar(n,b,prof,r) for r in atoms])
        trials['multinomial']+=1
        assert polar(n,b,prof,(0,1,2))==polar(n,b,prof+(nodes[-1],),(1,2))
        trials['zero index']+=1
    print('PASS ordinary label-space tests',dict(trials),flush=True)


def special():
    nodes=points(tail.G)
    count=0
    # Every positive degree-seven partition, with boundary, repeated and
    # mixed low profiles. The distinct low endpoints include (0,0).
    for H in range(2,8):
        for r in lift.partitions(7,H):
            for j in range(len(nodes)):
                prof=tuple(sorted(nodes[(j+2*i)%len(nodes)] for i in range(10-H)))
                right=verify(4,F(2,3),prof,r)
                assert right==lift.problem(prof,r)[1]==universal.target(prof,r,F(2,3),4)[1]
                count+=1
    for d in range(10,19):
        b=F(d-3,d)
        t=F(4,d+1)
        nodes=points((Z,t*F(7,10),t) if d<=12 else (Z,t))
        for H in (1,2,3):
            for r in lift.partitions(7,H):
                prof=tuple(nodes[i%len(nodes)] for i in range(d+1-H))
                assert verify(4,b,prof,r)==universal.target(prof,r,b,4)[1]
                count+=1
    print('PASS special lift94 and reg4 polarized right sides',count,flush=True)


def low_test():
    count=0
    def inspect(points0,b,k):
        # Restore two distinguishable coordinates even when equal. Divide
        # out multiplicities independently of fast_low.Scale.rhs().
        prof=tuple(points0)+tuple(points0[::2])
        groups=Counter(prof)
        y=fast_low.Scale(b,k).rhs(tuple(groups.values()),tuple(groups))
        want=[O]
        want.extend(sum(b*t+k*(f-t)/2 for t,f in prof if (t,f)==v) for v in groups)
        pairs=list(groups)
        for i,u in enumerate(pairs):
            for v in pairs[i:]:
                edges=[k*(a[0]*c[1]+a[1]*c[0])/2 for j,a in enumerate(prof) if a==u
                       for h,c in enumerate(prof) if c==v and h!=j]
                if edges:want.append(sum(edges))
        assert len(want)==len(y) and all(x*y[0]==a for x,a in zip(want,y))
        return want
    for source,d,N,M,j,key,bs,g,inside,poly in segments():
        if len(g)==2:g=(Z,g[-1]/3,g[-1]*F(3,4),g[-1])
        pts=points(g)[1:]
        direct=[]
        for b,k in poly:
            direct.append(inspect(pts,b,k))
            count+=1
        weights=[F(2*i+2,len(poly)*(len(poly)+1)) for i in range(len(poly))]
        b,k=combine(weights,poly)
        assert inspect(pts,b,k)==list(combine(weights,direct))
    for d,n in finite_rows.TABLE:
        key,b,k,g,inside,report=finite_rows.params(d,n)
        inspect(points(g)[1:],b,k)
        count+=1
    print('PASS low projection and coefficient interpolation',count,'row and fill vertices',flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    _,missing=inventory()
    low_test()
    scalar_test()
    special()
    grid_test(missing)
    print('PASS coefficient identities. No compressed weights read.')
