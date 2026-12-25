"""Independent checks for the small-row and small-column proof reductions.

Run in full_table_20261223 with Python assertions enabled.  Reads code and
prior local manifests only.  No law files, optimizer, or remote access.
Companion profile and coefficient audits check the other proof reductions.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement as multi, product
from math import comb, isqrt, prod
from pathlib import Path
from functools import lru_cache
import json
import re

import proof_catalog as cat
import replay_table
import certificate
import fast_low
import sparse_replay as sparse
import rows
import finite_rows
import preceding
import scalar
import verify_tail94 as tail
import verify_lift94 as lift


Z=F(0)
O=F(1)
HALF=F(1,2)
TABLES=(rows,cat.switch_rows,cat.band,cat.hinge)
STARTS=(9,12,16,19,23,26,30,34)
RAYS=(13,19,23,31,35,44,52,61)


def inventory():
    old=set()
    refs=[]
    for p in sorted(Path('.').glob('verified_*.json')):
        obj=json.loads(p.read_bytes())
        old.update(obj['files'])
        if p.name.startswith('verified_frontier'):
            refs.extend(obj['groups'])
    plans={}
    for tag,vals in [('row',range(8,32)),('column',range(4,12))]:
        for i in vals:
            name=tag+'-'+str(i)
            keys=replay_table.plan(name)
            assert keys and len(set(keys))==len(keys)
            plans[name]=set(keys)
    new=set().union(*(plans['row-'+str(d)] for d in range(8,16)),
                    *(plans['column-'+str(n)] for n in range(4,8)))
    missing=new-old
    assert (len(old),len(new),len(missing))==(974,113,55)
    assert sorted(k for k in missing if k.startswith('row'))==[
        'row10_n13_to_inf','row13_n12_to_inf','row14_n13_to_inf','row15_n14_to_inf']
    assert sorted(k for k in missing if k.startswith('fill'))==[
        'fill14_n12','fill15_n12','fill15_n13']
    assert {k for k in missing if k.endswith('_scalar')}=={f'n{i}_scalar' for i in range(4,8)}
    assert {k for k in missing if re.fullmatch(r'n\d+_d\d+',k)}=={
        f'n{n}_d{d}' for n in range(4,8) for d in range(4,9 if n==4 else 16)}
    assert {'reg4','tail94','lift94'}<=missing
    assert len(refs)==len(set(refs))
    for tag in refs:
        plans[tag]=set(replay_table.plan(tag))
    assert set().union(*plans.values())==old|missing
    print('PASS inventory plans',len(plans),'previous keys',len(old),
          'first eight rows and four columns',len(new),'no previous hash',len(missing))
    print('no previous hash by key',*sorted(missing))
    return plans,missing


def segments():
    for source in TABLES:
        for (d,start),spec in sorted(source.TABLE.items()):
            if not 8<=d<=31:continue
            stop,j=spec[:2]
            if source is rows:
                name,dim,j0,n,m,bs,g,inside=source.settings(d,start)
                assert (dim,j0,n,m)==(d,j,start,stop)
                assert g[-1]==F(spec[2],10000)
                points=rows.poly(d,j,bs)
            else:
                name,points,*rest=source.setup(d,start)
                cap,r=((spec[3],1) if source is cat.switch_rows else
                       spec[3:5] if source is cat.hinge else spec[2:4])
                bs=rows.knots(d,j,start,stop,r)
                g=(Z,F(cap,10000))
                inside=rows.central(d,j,bs)
                assert rest[0][-1]==g[-1]
                if source is not cat.switch_rows:assert rest[1][0][0][-1]==g[-1]
            yield source,d,start,stop,j,name,bs,g,inside,points


def plans_check(plans,spans):
    intersections=[]
    prefixes=0
    for d in range(8,32):
        keys=plans['row-'+str(d)]
        pieces=sorted((lo,hi,name) for _,dim,lo,hi,_,name,*_ in spans if dim==d)
        assert pieces and pieces[-1][1]==0
        refs=set()
        for n in range(4,pieces[0][0]):
            chosen=cat.key_for_cell(n,d)
            refs.update(chosen)
            prefixes+=1
        for i,(lo,hi,name) in enumerate(pieces):
            assert hi==0 if i==len(pieces)-1 else lo<=hi==pieces[i+1][0]-1
            assert name in keys
            refs.add(name)
            for n in range(lo,hi+1 if hi else lo+1):
                direct=set(cat.key_for_cell(n,d))
                if direct!={name}:
                    assert direct<=plans['column-'+str(n)]
                    intersections.append((d,n))
        if any(key.startswith('fill') for key in refs):
            refs.update(('hypergeom','hyperedge'))
        assert keys==refs,(d,keys^refs)
    assert intersections==[(8,9),(9,9)]
    for n,onset,start in zip(range(4,12),STARTS,RAYS):
        # Equivalent ceiling comparison without floating-point roots.
        def enough(d):
            return d>=2*n-1 and all(d>=n-1+p and
                (d-(n-1+p))**2>=(n-1)*p*(n-p) for p in range(2,n))
        assert enough(onset) and not enough(onset-1) and onset==cat.ONSET[n]
        keys=plans['column-'+str(n)]
        refs=set()
        for d in range(1,start+1):refs.update(cat.key_for_cell(n,d))
        if any(key.startswith('fill') for key in refs):
            refs.update(('hypergeom','hyperedge'))
        assert keys==refs,(n,keys^refs)
        end_key=('infinite4' if n==4 else f'n{n}_inf' if n<=8 else f'n{n}_posinf')
        assert cat.key_for_cell(n,start)==(end_key,)
        if n!=4:
            assert (cat.INF[n][1] if n<=8 else cat.positive_tail.TABLE[n][0])==start+1
    print('PASS closed row pieces',len(spans),'row prefix cells',prefixes,
          'dual assignments',intersections,'column onsets',STARTS,'rays d>=',RAYS)


def kap(d,j,b):
    # Reduced directly: j*(d*b-p)^2 / [p*d*(d-2p+1)].
    p=j+1
    return F(j,d*p*(d-2*p+1))*(d*b-p)**2


def deriv(d,j,b):
    p=j+1
    return F(2*j,p*(d-2*p+1))*(d*b-p)


def q(d,j,b):
    return 2*b-1-kap(d,j,b)


def bound(d,j,n,a,c):
    """Contain the smaller branch root via concavity. n=0 is its limit."""
    assert 1<=j and 2*j+2<=d and (n==0 or n>=j+1)
    assert F(j+1,d)<a<=c<1
    inv=F(1,n) if n else Z
    assert q(d,j,a)<=a*inv and q(d,j,c)>=c*inv
    assert 2-deriv(d,j,c)>inv
    assert 1+kap(d,j,c)>c*deriv(d,j,c)
    # Independent sign test with the closed-form lower root.
    p=j+1
    D=d-2*p+1
    if n:
        C=p*(2*n*(d-p)-D)
        R=p*D*(4*n*(d-p)*(n-p)+p*D)
        H=2*d*n*j
    else:
        C=p*(d-p)
        R=p*D*(d-p)
        H=d*j
    assert C-H*a>=0 and (C-H*a)**2>=R
    assert C-H*c<=0 or (C-H*c)**2<=R


def central(d,j,a,c,inner):
    p=j+1
    l,h=inner
    assert F(j*(d-j),d*(d-1))<=a*l and c*h<=F(p*(d-p),d*(d-1))
    assert 0<l<h<HALF
    # Rank-one slack, valid identically in b. Clear the factor d*b+p.
    delta=F(j*p,d*(d-2*j-1))
    for b in (O,F(2),F(3)):
        S=b*(d-1)/(d-2*j-1)
        v=j*S/(d-1)
        alpha=2*b-kap(d,j,b)
        assert S-b==2*v
        assert (2*S-alpha)*p==(delta+v)*(d*b+p)
        assert (2*S-alpha)*p*p==delta*(d*b+p)**2


def upper_h(t):
    x=1-2*t
    r=F(isqrt((x.numerator<<160)//x.denominator),1<<80)
    assert 0<r<1 and r*r<=x<(r+F(1,1<<80))**2
    return (1-r)**2/4


def coefficients(f,l,h,k):
    """Exact Bernstein coefficients by finite differences on the unit grid."""
    # Expand in Newton factors (k z-j)/(j+1), then elevate every z^i
    # to Bernstein degree k.  Test two further rational points.
    vals=[f(l+(h-l)*i/k) for i in range(k+1)]
    poly=[Z]*(k+1)
    basis=[O]
    for j in range(k+1):
        for i,x in enumerate(basis):poly[i]+=vals[0]*x
        vals=[b-a for a,b in zip(vals,vals[1:])]
        basis=[(x*k-y*j)/(j+1) for x,y in zip([Z]+basis,basis+[Z])]
    for z in (F(1,13),F(8,17)):
        assert f(l+z*(h-l))==sum(c*z**i for i,c in enumerate(poly))
    return [sum(poly[i]*F(comb(j,i),comb(k,i)) for i in range(j+1)) for j in range(k+1)]


def positive(f,l,h,k,strict=True,depth=0):
    coeff=coefficients(f,l,h,k)
    if min(coeff)>0 or (not strict and min(coeff)==0):return 1
    assert depth<24,(l,h,min(coeff))
    m=(l+h)/2
    return positive(f,l,m,k,strict,depth+1)+positive(f,m,h,k,strict,depth+1)


def poly_check(d,j,bs,poly):
    assert len(bs)>=2 and all(x<y for x,y in zip(bs,bs[1:]))
    want=[(x,kap(d,j,x)) for x in (bs[0],bs[-1])]
    for l,h in zip(bs,bs[1:]):
        m=(l+h)/2
        v=kap(d,j,h)-(h-m)*deriv(d,j,h)
        assert v==kap(d,j,l)+(m-l)*deriv(d,j,l)
        want.append((m,v))
    assert sorted(want)==list(poly)
    for x,y in poly:
        assert y<=kap(d,j,bs[0])+(x-bs[0])*(kap(d,j,bs[-1])-kap(d,j,bs[0]))/(bs[-1]-bs[0])
        assert all(y>=kap(d,j,t)+(x-t)*deriv(d,j,t) for t in bs)


def row_checks(spans):
    leaves=0
    vertices=0
    for source,d,N,M,j,key,bs,g,inside,poly in spans:
        a,c=bs[0],bs[-1]
        bound(d,j,N,a,c)
        bound(d,j,M,a,c)
        assert 2*N>d+1 and (M==0 or M>=N)
        assert 2-deriv(d,j,c)>F(1,N)
        assert g[0]==0 and all(x<y for x,y in zip(g,g[1:]))
        t=g[-1]
        assert inside[-1]<t<HALF
        central(d,j,a,c,inside[-2:])
        poly_check(d,j,bs,poly)
        vertices+=len(poly)
        if len(inside)==4:
            assert (d,N,j,M)==(11,11,2,0)
            aa,cc=rows.interval(d,1,N,M)
            bound(d,1,N,aa,cc)
            bound(d,1,M,aa,cc)
            central(d,1,aa,cc,inside[:2])
            assert inside[1]<inside[2] and aa<=F(6,11)<=cc<c
            assert q(11,1,F(6,11))==q(11,2,F(6,11))==0
            positive(lambda b:kap(11,2,b)-kap(11,1,b),F(6,11),c,2,False)
        else:assert len(inside)==2
        # Check all three high-label inequalities as polynomials on
        # the entire enclosing interval, independently of rows.block().
        H=upper_h(t)
        r=lambda b:q(d,j,b)
        tests=[(lambda b:2*b*b-(d+1)*r(b),2),
               (lambda b:4*b*(b-r(b))-b-(d-1)*r(b),3),
               (lambda b:b*((1-r(b))*t+b-1)-(d-1)*H*r(b)*kap(d,j,b),4),
               (lambda b:(1-r(b))*t+b-1,2)]
        counts=[positive(f,a,c,k) for f,k in tests]
        leaves+=sum(counts)
        print('segment',key,'j',j,'beta',a,c,'vertices',len(poly),
              'guard pieces',*counts,flush=True)
    print('PASS row interval guards',len(spans),'coefficient vertices',vertices,
          'positive Bernstein leaves',leaves)

def curve(t):
    return t,t/(1-2*t)


def tangent(t,x):
    return (x-2*t*t)/(1-2*t)**2


def points(grid):
    """Build consecutive intersections from lines, including both endpoints."""
    assert 0<=grid[0]<grid[-1]<HALF and all(a<c for a,c in zip(grid,grid[1:]))
    result=[curve(grid[0])]
    for l,r in zip(grid,grid[1:]):
        al,ar=tangent(l,Z),tangent(r,Z)
        dl,dr=tangent(l,O)-al,tangent(r,O)-ar
        x=(al-ar)/(dr-dl)
        assert l<x<r and 0<dl<dr
        result.append((x,tangent(r,x)))
    result.append(curve(grid[-1]))
    assert result==tail.hull(grid)
    contained(result,grid)
    return result


def contained(pts,g):
    x,y=g[0],g[-1]
    for t,z in pts:
        assert x<=t<=y and z*(1-2*x)*(1-2*y)<=t-2*x*y
        assert all(z>=tangent(u,t) for u in g)


def restrict(g,a,c):
    assert g[0]<=a<c<=g[-1]
    p=points((a,)+tuple(t for t in g if a<t<c)+(c,))
    contained(p,g)
    return p


def shape(g,inner,positive):
    full=points(g)
    if inner is None:
        return full[int(positive):],None
    l,h=inner
    left=restrict(g,g[0],l)
    right=restrict(g,h,g[-1])
    if positive:
        assert full[1][0]==full[1][1]>0
        assert left[1][0]==left[1][1]>0
    return full[int(positive):],set(left[int(positive):]+right)


def cell(n,d):
    if d in preceding.TABLE[n]:
        spec=preceding.cell(n,d)
    else:
        spec=next(x for x in cat.regular_cells(n) if x[1]==d)
    key,dd,nn,b,g,inside=spec
    assert (key,dd,nn)==(f'n{n}_d{d}',d,n)
    assert b>=F(d+1-n,d) and F(n,2*n-1)<b<1
    assert g[0]==0 and g[-1]==(1-b)/(1-b/n)
    if inside is not None:
        j=3 if (n,d)==(5,12) else preceding.TABLE[n][d][0]
        a,c=preceding.root_bounds(d,n,j)
        bound(d,j,n,a,c)
        central(d,j,a,c,inside)
        assert b<=a and inside[-1]<g[-1]
    else:assert b==F(d+1-n,d)
    return spec


def finite(key,stats):
    d,n=map(int,key[4:].split('_n'))
    j=finite_rows.TABLE[d,n][0]
    a,c=preceding.root_bounds(d,n,j)
    bound(d,j,n,a,c)
    _,b,k,g,inside,report=finite_rows.params(d,n)
    central(d,j,a,c,inside)
    assert F(n,2*n-1)<b<=a and k==2*b-1-b/n
    theta=(1-b)/(1-b/n)
    assert 2*n>d+1 and theta<g[-1]<HALF and len(report)==d
    assert n*((1-b/n)*g[-1]+b-1)>(d-1)*k*upper_h(g[-1])
    for H in range(2,d+2):
        A=n-(d+1-H)*theta
        tag=report[d+1-H]
        assert tag in 'HP' and A>0
        if tag=='H':assert A/theta>=2*n-2
        else:
            assert 2*b*A>=H
            assert b*(n-1)*A/(n*(n+H-2))>=F(1,4)
        stats[tag]+=1
    return d,n,b,k,g,inside


def layers(boxes,edge=None):
    prev=edge
    for g,a,c in boxes:
        pts=points(g)
        if prev:contained(pts,prev)
        assert g[0]<=a<c<=g[-1]
        if a>g[0]:
            mark=restrict(g,g[0],a)
            if g[0]==0:assert mark[1][0]==mark[1][1]>0
        if c<g[-1]:restrict(g,c,g[-1])
        prev=g
    return a,c


def additional(plans,spans):
    keys=set().union(*plans.values())
    stats=Counter()
    seen=set()
    for key in sorted(keys):
        if key.startswith('fill'):
            d,n,b,k,g,inside=finite(key,stats)
            shape(g,inside,True)
            stats['fill']+=1
        elif re.fullmatch(r'n\d+_d\d+',key):
            n,d=map(int,key[1:].split('_d'))
            _,_,_,b,g,inside=cell(n,d)
            shape(g,inside,certificate.omit_zero(n,d))
            stats['ordinary']+=1
        elif re.fullmatch(r'nest\d+_d\d+_.+',key):
            n,d=map(int,key[4:].replace('_d','_').split('_')[:2])
            if (n,d) in seen:continue
            seen.add((n,d))
            base,b,g,boxes=cat.nested.specs(n,d)
            j=cat.nested.TABLE[n,d][0]
            a,c=preceding.root_bounds(d,n,j)
            bound(d,j,n,a,c)
            assert F(n,2*n-1)<b<=a and b>=F(d+1-n,d)
            assert g[-1]==(1-b)/(1-b/n)
            points(g)
            lo,h=layers(boxes)
            central(d,j,a,c,(lo,h))
            if base+'_outer' not in keys:contained(points(boxes[0][0]),g)
            if base+'_multi' in keys:
                assert base+'_face' in keys
            else:
                assert f'slots{n}_d{d}' in keys or any(k.startswith(f'grad{n}_d{d}_h2') for k in keys)
            assert all(f'{base}_level{i}' in keys for i in range(len(boxes)))
            stats['nested']+=1
            stats['levels']+=len(boxes)
    graded_ids=set()
    for key in keys:
        if not key.startswith(('grad','slots')):continue
        token=re.match(r'(?:grad|slots)(\d+)_d(\d+)',key)
        n,d=map(int,token.groups())
        if (n,d) in graded_ids:continue
        graded_ids.add((n,d))
        if f'slots{n}_d{d}' in keys:
            groups=[cat.slots.group(n,d)]
            stats['slots']+=1
        else:
            groups=list(cat.graded.groups(n,d))
            stats['graded']+=1
        if (n,d) in cat.graded.REG:
            tag,_,_,b,g,_=cat.graded.regular_spec(n,d)
            assert tag in keys and b==F(d+1-n,d)
            points(g)
        else:
            assert (n,d) in seen
            _,b,g,_=cat.nested.specs(n,d)
            assert g==groups[0][-1]
        nxt=2
        prev=None
        for tag,left,right,b0,g in groups:
            assert left==nxt and left<=right<=d+1 and tag in keys
            assert b0==b and g[0]==0 and g[-1]==(1-b)/(1-b/n)
            points(g)
            if prev:contained(points(prev),g)
            prev=g
            nxt=right+1
            stats['graded groups']+=1
        assert nxt==d+2
    for source,d,N,M,j,key,bs,g,inside,poly in spans:
        if source is rows:
            if len(inside)==2:shape(g,inside,True)
            else:
                a,b,c,e=inside
                for x,y in zip((Z,a,b,c,e),(a,b,c,e,g[-1])):restrict(g,x,y)
        else:
            res=source.setup(d,N)
            if source is cat.band:
                _,_,face,boxes,_=res
                points(face)
                assert layers(boxes,face)==inside
            if source is cat.switch_rows:
                _,_,outer,inner,cuts,*_=res
                shape(outer,(inner[0],inner[-1]),True)
                contained(points(inner),outer)
                bridge(d,N,M,j,bs,source.TABLE[d,N][2],inner,cuts)
            if source is cat.hinge:
                _,_,face,boxes,final=res
                points(face)
                inner,*cuts,u,v=final
                assert layers(boxes,face)==(inner[0],inner[-1])
                contained(points(inner),boxes[-1][0])
                bridge(d,N,M,j,bs,source.TABLE[d,N][2],inner,cuts)
                A,x,t,y,B=inner
                contained(points((A,x,u,t)),inner)
                contained(points((t,v,y,B)),inner)
    print('PASS polygon and auxiliary grids',dict(stats))


def bridge(d,N,M,j,bs,p,inner,cuts):
    # Directly bound the unreduced rational formula, clearing R and b.
    # This does not use coupled_layers.ratio or its six evaluation points.
    lo,hi=rows.interval(d,j,N,M,10)
    assert bs[0]<=lo<hi<=bs[-1]
    bound(d,j,N,lo,hi)
    bound(d,j,M,lo,hi)
    assert p>=2 and 2*p+2<=d and N>=p+1 and j in (p-1,p)
    A,Z0=inner[0],inner[-1]
    x,L,H,y=cuts
    for a,h in ((x,L),(H,y)):
        restrict(inner,A,a)
        restrict(inner,h,Z0)
    assert A<x<L<=H<y<Z0
    Zp=F(p*(d-p),d*(d-1))
    assert F((p-1)*(d-p+1),d*(d-1))<=lo*A
    assert hi*L<=Zp<=lo*H
    assert hi*Z0<=F((p+1)*(d-p-1),d*(d-1))
    s=F(d-1,d-2*p+1)
    t=F(d-1,d-2*p-1)
    def forms(b):
        alpha=2*b-kap(d,j,b)
        R=2*F(p,d)*b*Zp-alpha*Zp**2-F(p*(p-1),d*(d-1))*b*b
        u=F(p,d)*b-alpha*Zp+s*b*(Zp-b*F(p-1,d-1))
        v=F(p,d)*b-alpha*Zp+t*b*(Zp-b*F(p,d-1))
        # R is b^2 R_original, u,v are b times H_-,H_+.
        top=(d-1)*((b*(s+t)-alpha)*R-u*v)
        den=d*s*t*b*b*R
        return (R, R*(2*b*s-alpha)-u*u, R*(2*b*t-alpha)-v*v,
                top-den,den-d*s*top*(Zp-b*x),den-d*t*top*(b*y-Zp))
    for i,k in enumerate((2,4,4,4,5,5)):
        positive(lambda b:forms(b)[i],lo,hi,k,i==0)
    print('PASS coupled original terms',d,N,M)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    plans,missing=inventory()
    spans=list(segments())
    plans_check(plans,spans)
    row_checks(spans)
    additional(plans,spans)
    print('PASS reductions and endpoints. No compressed weights read.')
