"""Faster construction and integer replay for low binary groups.

The file ordering and atom numbering are exactly those used by rows.py,
finite_rows.py and nested.py. Numerical imports are confined to discovery.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import islice
from math import lcm
import gzip
import json
import sys
from certificate import path
from sparse_replay import atom, choices, fields, clear
import rows
import nested
import finite_rows


class Scale:
    def __init__(self,b,k):
        self.b=b
        self.k=k
        self.den=lcm(b.denominator,k.denominator)
        self.coords={}
        self.products={}

    def data(self,v):
        if v not in self.coords:
            t,f=v
            m=2*self.b*t+self.k*(f-t)
            self.coords[v]=(m.numerator,m.denominator)
        return self.coords[v]

    def entry(self,v,w):
        pair=(v,w)
        if pair not in self.products:
            q=self.k*(v[0]*w[1]+v[1]*w[0])
            self.products[pair]=(q.numerator,q.denominator)
        return self.products[pair]

    def rhs(self,k,points):
        cuts=fields(k,())[0]
        means=[self.data(v)for v in points]
        f=[self.entry(points[i],points[j])for i,j in cuts]
        scale=lcm(*(v[1]for v in means+f))
        y=[2*scale]
        y.extend(k[i]*a*(scale//b)for i,(a,b)in enumerate(means))
        y.extend(k[i]*(k[j]-(i==j))*a*(scale//b)for (i,j),(a,b)in zip(cuts,f))
        return y


@lru_cache(100000)
def entries(k,n,i):
    assert 0<=i<choices(k+(n,),n)[-1]
    a=atom(k+(n,),n,i)[:-1]
    values=[1,*a]
    values.extend(a[u]*(a[v]-(u==v))for u,v in fields(k,())[0])
    return tuple((j,v)for j,v in enumerate(values)if v)


def check(k,n,y,line):
    den,w=json.loads(line)
    assert type(den)==int and den>0 and w
    z=[0]*len(y)
    for i,b in w:
        assert type(i)==type(b)==int and b>0
        for j,v in entries(k,n,i):z[j]+=v*b
    assert all(u*y[0]==den*v for u,v in zip(z,y))
    return len(w)


@lru_cache(40)
def model(n,cap):
    from fast_basis import LinearSystem
    return LinearSystem(rows.matrix(cap,n))


def solve(k,n,perm,points,scale):
    from compact_build import rank
    kk=tuple(k[i]for i in perm)
    y=scale.rhs(kk,tuple(points[i]for i in perm))
    short=tuple(min(v,(9*v+19)//20+1)for v in kk)
    if choices(kk+(n,),n)[-1]<360:short=kk
    for caps in dict.fromkeys([short,kk]):
        sol=model(n,caps).solve(y)
        if sol:
            if caps==k and all(j==v for j,v in enumerate(perm)):
                return sol
            den,w=json.loads(sol)
            idx=tuple(perm.index(j)for j in range(len(k)))
            result=[]
            for c,z in w:
                a=atom(caps+(n,),n,c)
                j=rank(k+(n,),n,tuple(a[i]for i in idx)+(a[-1],))
                result.append((j,z))
            return json.dumps((den,result),separators=(',',':'))+'\n'
    raise ArithmeticError((k,points,scale.b,scale.k))


def run(key,n,params,profiles,building=False):
    if not __debug__:raise RuntimeError('Run without -O')
    scales=[Scale(b,k)for b,k in params]
    def generate(seq):
        for v in profiles():
            h=Counter(v)
            k=tuple(h.values())
            points=tuple(h)
            perm=tuple(sorted(range(len(k)),key=lambda i:-k[i]))
            for scale in scales:
                line=next(seq,None)
                if line is None:
                    line=solve(k,n,perm,points,scale)
                yield line
    def replay():
        total=hits=0
        with gzip.open(path(key),'rb')as f:
            for v in profiles():
                h=Counter(v)
                points=tuple(h)
                k=tuple(h.values())
                for scale in scales:
                    hits+=check(k,n,scale.rhs(k,points),f.readline())
                    total+=1
            assert not f.read()
        clear()
        entries.cache_clear()
        model.cache_clear()
        rows.matrix.cache_clear()
        print('PASS',key,'laws',total,'atoms',hits,'integer replay',flush=True)
        return total
    print('begin',key,'build'if building else 'check',flush=True)
    if building:
        from resume import write
        return write(key,generate,replay)
    return replay()


def layers(n,d,building=False,only=()):
    key,b,g,boxes=nested.specs(n,d)
    total=0
    available=dict(nested.pieces(n,d))
    assert set(only)<=set(available)
    for name in only or tuple(available):
        def seq():return dict(nested.pieces(n,d))[name]
        total+=run(key+'_'+name,min(n,d),[(b,2*b-1-b/n)],seq,building)
    return total


def fill(d,n,building=False):
    key,b,k,g,inner,report=finite_rows.params(d,n)
    return run(key,min(n,d),[(b,k)],lambda:rows.profiles(d,g,inner),building)


def segment(d,n,building=False):
    args=rows.settings(d,n)
    rows.check_parameters(*args)
    key,_,j,_,stop,bs,g,inner=args
    assert len(inner)==2
    return run(key,min(n,d),rows.poly(d,j,bs),lambda:rows.profiles(d,g,inner),building)


def self_test():
    count=cols=0
    for d,n in [(8,9),(16,15),(17,15),(17,21)]:
        key,_,j,_,stop,bs,g,inner=rows.settings(d,n)
        for v in islice(rows.profiles(d,g,inner),0,190,17):
            h=Counter(v)
            k=tuple(h.values())
            A,s,z=rows.forms(v,n)
            for b,kap in rows.poly(d,j,bs):
                u=Scale(b,kap).rhs(k,tuple(h))
                assert [F(t,u[0])for t in u]==rows.rhs(s,z,b,kap)
                count+=1
            m=min(d,n)
            assert len(A[0])==choices(k+(m,),m)[-1]
            for col in range(0,len(A[0]),max(1,len(A[0])//17)):
                q=dict(entries(k,m,col))
                assert all(q.get(j,0)==a[col]for j,a in enumerate(A))
                cols+=1
    print('PASS direct low numerators against rows.forms',count,'atoms checked',cols,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    mode=sys.argv[1]
    assert mode in ('build','check','test')
    if mode=='test':self_test()
    else:
        for spec in sys.argv[2:]:
            name,i,j=spec.split('/')
            {'fill':fill,'row':segment,'layers':layers}[name](int(i),int(j),mode=='build')
