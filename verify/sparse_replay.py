"""Direct replay on occupied atoms only. Standard library and integer arithmetic.

Indices use the original order of sums_exact. This checker recovers a column
from its index by counting bounded compositions. It never constructs the full
array of columns. Cross-checks against universal.target are in self_test().
"""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from math import lcm
from bisect import bisect_right
import json
import gzip


@lru_cache(240000)
def choices(caps,n):
    if len(caps)==1:return (1,) if n<=caps[0] else (0,)
    s=0
    out=[]
    for i in range(min(n,caps[0])+1):
        s+=choices(caps[1:],n-i)[-1]
        out.append(s)
    return tuple(out)


@lru_cache(160000)
def atom(caps,n,index):
    if len(caps)==1:
        assert index==0 and n<=caps[0]
        return (n,)
    row=choices(caps,n)
    i=bisect_right(row,index)
    return (i,)+atom(caps[1:],n-i,index-(row[i-1] if i else 0))


@lru_cache(8192)
def fields(k,l):
    lens=k+l
    return (tuple((i,j)for i in range(len(lens))for j in range(i,len(lens))
                  if i!=j or i>=len(k) or k[i]>1),
            tuple(i for i in range(len(k),len(lens)) if lens[i]>1))


def balanced(q,h):
    a,z=divmod(q,h)
    return a*((a-1)*h+2*z)


@lru_cache(72000)
def entries(k,l,n,i):
    caps=k+(n,)*len(l)
    h=k+l
    pairs,extra=fields(k,l)
    count=choices(caps,n)[-1]
    if i>=count:
        assert i<count+len(extra)
        return ((1+len(h)+len(pairs)+i-count,1),)
    a=atom(caps,n,i)
    values=[1,*a]
    values.extend(a[u]*(a[v]-(u==v))for u,v in pairs)
    values.extend(balanced(a[u],h[u])for u in extra)
    return tuple((j,v)for j,v in enumerate(values) if v)


class IntegerTarget:
    def __init__(self,n,b,nodes):
        self.n=n
        th=(1-b)/(1-b/n)
        self.last=(th,th/(1-2*th))
        assert F(n,2*n-1)<b<1
        alpha=1+b/n
        kap=2*b-alpha
        data={v:(v[0],kap*v[1])for v in set(nodes)|{self.last}}
        S=self.S=lcm(b.denominator,alpha.denominator,kap.denominator,
                     *(v.denominator for pair in data.values()for v in pair))
        self.A,self.K,self.b=(int(z*S)for z in (alpha,kap,b))
        self.eta=S-self.b
        self.th=int(th*S)
        assert th*S==self.th and self.eta==(1-b)*S
        self.pairs={}
        for v,(x,z) in data.items():
            X,Z=int(x*S),int(z*S)
            assert x*S==X and z*S==Z
            self.pairs[v]=(X,Z,2*X*Z+self.K*X-Z*S)
        assert self.pairs[self.last]==(self.th,self.eta,0)

    def args(self,profile,parts):
        if isinstance(profile,dict):lo=profile
        else:lo=Counter(v for v in profile if v!=(0,0))
        hi=Counter(parts)
        k=tuple(lo.values())
        l=tuple(hi.values())
        d=sum(parts)
        assert d>=2 and min(parts)>0
        r=tuple(hi)
        u=d-1
        P=d*u
        S=self.S
        a=self.A
        t=self.th
        e=self.eta
        n=self.n
        g=len(k)
        h=k+l
        labels=[self.pairs[v] for v in lo]
        X=n*S-t*len(parts)-sum(c*v[0]for c,v in zip(k,labels))
        Y=n*S-self.b-e*len(parts)-sum(c*v[1]for c,v in zip(k,labels))
        Q=2*X*Y-sum(c*v[2]for c,v in zip(k,labels))
        R=e*X+t*Y
        E=2*R+self.K*X-Y*S
        den=2*S*S*P
        y=[den]
        y.extend(P*c*(a*x+z*S)for c,(x,z,w)in zip(k,labels))
        y.extend(c*(2*t*S*P+(a*X+Y*S)*u*v)for c,v in zip(l,r))
        diag=[0]*g+[E*u*v+Q*v*(v-1)for v in r]
        cuts,extra=fields(k,l)
        for i,j in cuts:
            scale=h[i]*(h[j]-(i==j))
            if i<g:
                x,z,w=labels[i]
                if j<g:
                    s,f,_=labels[j]
                    value=(x*f+s*z)*P
                else:
                    value=(e*x+t*z)*P+(x*Y+X*z+w)*u*r[j-g]
            elif scale:
                v,w=r[i-g],r[j-g]
                value=2*t*e*P+R*u*(v+w)+Q*v*w
            else:value=0
            assert value>=0
            y.append(scale*value+(i==j)*h[i]*diag[i])
        y.extend(h[i]*diag[i] for i in extra)
        assert min(y)>=0
        return tuple(min(n,v)for v in k),tuple(min(n,v)for v in l),y

    def check(self,args,line):
        k,l,y=args
        den,pairs=json.loads(line)
        assert type(den)==int and den>0 and pairs
        caps=k+(self.n,)*len(l)
        count=choices(caps,self.n)[-1]
        size=count+len(fields(k,l)[1])
        assert len(y)==1+len(k)+len(l)+sum(map(len,fields(k,l)))
        out=[0]*len(y)
        hits=0
        for i,w in pairs:
            assert type(i)==type(w)==int and 0<=i<size and w>0
            hits+=i<count
            for j,v in entries(k,l,self.n,i):
                out[j]+=v*w
        assert all(v*y[0]==den*t for v,t in zip(out,y))
        return hits


def clear():
    choices.cache_clear()
    atom.cache_clear()
    entries.cache_clear()
    fields.cache_clear()


def multi(f,d,grid,positive,codec):
    from certificate import many_active,required
    hits=0
    counts=Counter()
    stats=Counter()
    for H,small in many_active(d,grid,positive):
        D=json.loads(f.readline())
        assert type(D)==int and 2<=D<=512
        stats[D]+=1
        initial=Counter(v for v in small if v!=(0,0))
        for r in required(H,D):
            lo=initial.copy()
            if H>len(r):lo[codec.last]=H-len(r)
            hits+=codec.check(codec.args(lo,r),f.readline())
            counts[len(r)]+=1
    return hits,sum(counts.values()),stats


def read_cell(key,d,n,b,grid,inner=None):
    from certificate import data,path,one_active,hull,omit_zero
    if not __debug__:raise RuntimeError('Run without -O')
    data(d,n,b,grid,inner)
    nodes=hull(grid)
    if inner:
        a,z=inner
        nodes=nodes+hull([x for x in grid if x<a]+[a])+hull([z]+[x for x in grid if x>z])
    codec=IntegerTarget(n,b,nodes)
    hits=total=0
    positive=omit_zero(n,d)
    with gzip.open(path(key),'rb')as f:
        for prof in one_active(d,grid,inner,positive):
            hits+=codec.check(codec.args(prof,(2,)),f.readline())
            total+=1
        h,c,stats=multi(f,d,grid,positive,codec)
        assert not f.read()
    clear()
    print('PASS',key,'laws',total+c,'atoms',hits+h,'sparse degrees',dict(stats),flush=True)
    return total+c


def nested_multi(n,d):
    from nested import specs
    from certificate import path,hull
    if not __debug__:raise RuntimeError('Run without -O')
    key,b,grid,_=specs(n,d)
    key+='_multi'
    codec=IntegerTarget(n,b,hull(grid))
    with gzip.open(path(key),'rb')as f:
        h,c,stats=multi(f,d,grid,True,codec)
        assert not f.read()
    clear()
    print('PASS',key,'laws',c,'atoms',h,'sparse degrees',dict(stats),flush=True)
    return c


def self_test():
    from universal import target
    from certificate import hull
    from random import Random
    from preceding import cell
    import regular9
    rng=Random(476328)
    tests=cols=0
    for args in (cell(4,7),cell(6,13),cell(8,21),cell(10,18),regular9.cell(28),regular9.cell(43)):
        _,d,n,b,grid,inner=args
        nodes=hull(grid)
        codec=IntegerTarget(n,b,nodes)
        for _ in range(21):
            parts=tuple(sorted(rng.choices([1,2,3,4,5],k=rng.randint(1,min(d,6)))))
            if sum(parts)==1:parts=(2,)
            prof=rng.choices(nodes,k=d+1-len(parts))
            k,l,y=codec.args(prof,parts)
            A,r,N=target(prof,parts,b,n)
            assert len(A)==len(y) and all(x==v*y[0]for x,v in zip(y,r))
            assert N==choices(k+(n,)*len(l),n)[-1]
            assert N+len(fields(k,l)[1])==len(A[0])
            for i in sorted(set(rng.choices(range(N),k=8))|set(range(N,len(A[0])))|{0,N-1}):
                col=dict(entries(k,l,n,i))
                assert all(col.get(j,0)==row[i]for j,row in enumerate(A))
                cols+=1
            tests+=1
    clear()
    print('PASS sparse index and integer target against full systems',tests,cols,flush=True)


if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Run without -O')
    self_test()
    for item in sys.argv[1:]:
        from preceding import cell
        n,d=map(int,item.split('/'))
        read_cell(*cell(n,d))
