"""Enumerate the coefficient domains of all 55 certificates without old hashes.

This file checks coverage of virtual profiles, not the law weights.  Adaptive
Bernstein degrees are assigned during the separate compressed-file replay.
The d=11 double-center interval is checked as an additional boundary case.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement as multi
from math import comb
import re
import certificate
import scalar
import rows
import two_centers
import verify_tail94 as tail
import verify_lift94 as lift
import verify_reg4
from universal_baseline_audit import inventory,points,restrict,shape,cell,finite


def count(n,d):
    return comb(n+d-1,d) if n else int(d==0)


def codes(values):
    """The generator holds a small fixed tuple of rational points."""
    index={v:i for i,v in enumerate(values)}
    assert len(index)==len(values)<256
    cache={}
    def code(v):
        key=id(v)
        item=cache.get(key)
        if item is None:
            item=cache[key]=(v,index[v])
        assert item[0] is v
        return item[1]
    return code


def single(seq,d,nodes,ends):
    full=set(nodes)
    assert len(full)==len(nodes)
    if ends is None:ends=full
    # An explicit slot must land in ends. All other d-1 slots land in
    # full. Count admitted multisets in two disjoint families.
    values=sorted(full-ends)+sorted(full&ends)+sorted(ends-full)
    k=len(full)
    r=len(full-ends)
    limit=count(k,d)-count(r,d)+len(ends-full)*count(k,d-1)
    code=codes(values)
    actual=set()
    for v in seq:
        assert len(v)==d
        sig=bytes(sorted(map(code,v)))
        assert sig[-1]>=r and sig[-2]<k and sig not in actual
        actual.add(sig)
    assert len(actual)==limit
    return limit


def mixed(d,g,positive):
    # The right endpoint is assigned to the high group before choosing D.
    nodes=points(g)[int(positive):-1]
    if positive:assert nodes[0][0]==nodes[0][1]>0
    code=codes(nodes)
    expect_h=2
    actual=set()
    def size(h):
        want=count(len(nodes),d+1-h)
        assert len(actual)==want
        return want
    total=0
    for H,v in certificate.many_active(d,g,positive):
        if H!=expect_h:
            total+=size(expect_h)
            actual.clear()
            expect_h+=1
        assert H==expect_h and len(v)==d+1-H
        sig=bytes(sorted(map(code,v)))
        assert sig not in actual
        actual.add(sig)
    assert expect_h==d+1
    total+=size(expect_h)
    # Hockey-stick sum, including the last (empty low group) case.
    assert total==comb(len(nodes)+d-1,d-1)
    return total


def double():
    # Directly form the union of the three exterior slot tests and the
    # ordered pair of interior slot tests before identifying permutations.
    key,d,j,n,m,bs,g,inside=rows.settings(11,11)
    a,b,c,e=inside
    base=points(g)[1:]
    outer=set(restrict(g,g[0],a)[1:]+restrict(g,b,c)+restrict(g,e,g[-1]))
    left=set(restrict(g,a,b))
    right=set(restrict(g,c,e))
    assert (outer,left,right)==two_centers.pieces(g,inside)
    code=codes(sorted(set(base)|outer|left|right))
    normal=tuple(map(code,base))
    req=set()
    singles=set(map(code,outer))
    pairs={(code(x),code(y)) for x in left for y in right}
    for rest in multi(normal,d-1):
        req.update(bytes(sorted(rest+(u,))) for u in singles)
    for rest in multi(normal,d-2):
        req.update(bytes(sorted(rest+pair)) for pair in pairs)
    total=len(req)
    for prof in two_centers.profiles_two(d,g,inside):
        sig=bytes(sorted(map(code,prof)))
        req.remove(sig)
    assert not req
    print('PASS extra double-center',key,'profiles',total,
          'fixed degree laws',total*len(rows.poly(d,j,bs)),flush=True)


def partitions(D,H,zero=False):
    # Independent integer partition recursion, selecting the largest
    # remaining part first. Zero slots are legal only in scalar tasks.
    def rec(t,k,h):
        if k==0:
            if t==0:yield ()
            return
        for v in range(min(h,t),-1 if zero else 0,-1):
            if not t<=v*k:break
            if not zero and t-v<k-1:continue
            for r in rec(t-v,k-1,v):yield r+(v,)
    return set(rec(D,H,D))


def scalar_cases(n):
    D=2*n-1
    expected={(k,r) for H in range(1,5) for k in range(5-H)
              for r in partitions(D,H,True)}
    total=len(expected)
    for k,r,_ in scalar.tasks(n):
        expected.remove((k,r))
    assert not expected
    return total


def special():
    # C(9,4) has one analytic central cube, one exterior union, and a
    # fixed degree-seven lift. Reg4 also has degree seven.
    h=points(tail.G)
    left=restrict(tail.G,F(0),tail.L)
    right=restrict(tail.G,tail.R,tail.U)
    center=set(multi([tail.node(tail.L),tail.node(tail.R)],9))
    def seq():
        for tag,v,_ in tail.tasks():
            if tag=='center':center.remove(v)
            else:
                assert tag=='outer'
                yield v
    outer=single(seq(),9,h,set(left+right))
    assert outer==11001 and not center
    print('PASS tail94 center',10,'outer',outer,flush=True)
    def verify(seq,d,nodes,first):
        code=codes(nodes)
        parts={H:partitions(7,H) for H in range(first,8)}
        sets={H:set() for H in parts}
        for H,v,r in seq:
            assert len(v)==d+1-H and r in parts[H]
            sig=bytes(sorted(map(code,v)))+bytes(r)
            assert sig not in sets[H]
            sets[H].add(sig)
        assert all(len(sw)==count(len(nodes),d+1-H)*len(parts[H])
                   for H,sw in sets.items())
        return sum(map(len,sets.values()))
    T=verify(((H,v,r) for H,v,r,_ in lift.tasks()),9,h,2)
    assert T==19863
    print('PASS lift94 coefficients',T,flush=True)
    expected=Counter()
    for d in range(10,19):
        b=F(d-3,d)
        t=F(4,d+1)
        g=(F(0),t*F(7,10),t) if d<=12 else (F(0),t)
        expected[d]=verify(verify_reg4.cases(d,4,b,7,g),d,points(g),1)
    print('PASS reg4 degree-seven coefficients',dict(expected),flush=True)
    return {'tail94':outer+10,'lift94':T,'reg4':sum(expected.values())}


def main():
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    _,missing=inventory()
    verified={}
    multiple=Counter()
    for key in sorted(missing):
        if re.fullmatch(r'n\d+_d\d+',key):
            n,d=map(int,key[1:].split('_d'))
            _,_,_,b,g,inner=cell(n,d)
            positive=n==7 and d>=14
            assert positive==certificate.omit_zero(n,d)
            nodes,ends=shape(g,inner,positive)
            seq=certificate.one_active(d,g,inner,positive)
            verified[key]=single(seq,d,nodes,ends)
            multiple[key]=mixed(d,g,positive)
            print('PASS',key,'one',verified[key],'multiple profiles',multiple[key],
                  'omitting zero',positive,flush=True)
        elif key.startswith(('row','fill')):
            if key.startswith('row'):
                d,n=map(int,key[3:].split('_to_')[0].split('_n'))
                _,_,j,_,stop,bs,g,inner=rows.settings(d,n)
                q=len(rows.poly(d,j,bs))
                assert not stop
            else:
                d,n,_,_,g,inner=finite(key,Counter())
                q=1
            size=single(rows.profiles(d,g,inner),d,*shape(g,inner,True))
            verified[key]=q*size
            print('PASS',key,'profiles',size,'vertices',q,'laws',q*size,flush=True)
        elif key.endswith('_scalar'):
            verified[key]=scalar_cases(int(key[1:-7]))
            print('PASS',key,'laws',verified[key],flush=True)
    verified.update(special())
    assert set(verified)==missing and len(multiple)==41
    print('PASS no-prior-hash keys',len(verified),'fixed law count',sum(verified.values()),
          'profiles with adaptive degree',sum(multiple.values()),flush=True)
    double()
    for D in range(2,25):
        parts=set()
        for H in range(2,min(16,D)+1):
            parts.update(partitions(D,H))
            actual=list(certificate.required(H,D))
            assert set(actual)==parts and len(actual)==len(parts)
    print('PASS positive partition recurrence for D=2..24 and H<=16. No weights read.')


if __name__=='__main__':main()
