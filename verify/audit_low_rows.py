"""Separate checker for the two small unbounded-budget certificates.

Recreates the convex hulls from intersections of tangent lines, decodes
mixed-radix indices without using the LP matrix, restores every labelled
moment by symmetrisation, and verifies a quartic cap on the entire interval.
Only Python's standard library is used.
"""
from fractions import Fraction as Q
import gzip
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
from math import comb
from pathlib import Path


def beta_curve(d,x):
    return (d*x-2)**2/(2*d*(d-3))


def cap(d,a,b,T):
    # Q(b)=b/n. These signs identify the smaller root for every n>=12.
    c=lambda v:beta_curve(d,v)
    q=lambda v:2*v-1-c(v)
    assert Q(2,d)<a<b<1 and q(a)<0<q(b)-b/12
    assert 2-(d*b-2)/(d-3)>Q(1,12)
    def H(y):return y*((1-q(y))*T+y-1)-d*T*c(y)*q(y)/2
    # H has degree at most 4. Bernstein coordinates are determined exactly
    # by the five values on a grid, via the invertible evaluation map.
    m=[[Q(comb(4,j)*i**j*(4-i)**(4-j),256) for j in range(5)]+[H(a+(b-a)*i/4)]
       for i in range(5)]
    for j in range(5):
        m[j]=[v/m[j][j] for v in m[j]]
        for i in range(5):
            if i!=j:m[i]=[v-m[i][j]*w for v,w in zip(m[i],m[j],strict=True)]
    bs=[v[-1] for v in m]
    assert min(bs)>Q(4,10000) if d==6 else min(bs)>Q(4,100000)
    print('PASS single quartic cap d =',d,'minimum Bernstein coefficient',min(bs))


def polygon(grid,f,derivative):
    knots=[]
    for x in grid:
        k=derivative(x)
        knots.append((k,f(x)-k*x))
    vertices=[(grid[0],f(grid[0]))]
    for (k,y),(l,z) in zip(knots,knots[1:]):
        assert k<l
        x=(y-z)/(l-k)
        assert vertices[-1][0]<x<grid[-1]
        assert k*x+y==max(s*x+t for s,t in knots)
        vertices.append((x,k*x+y))
    vertices.append((grid[-1],f(grid[-1])))
    return vertices


def recheck(d):
    if d==6:
        a,b,T,L,R=map(Q,['.516836','.545147','.484','.3225','.484'])
        knots=[a,(a+b)/2,b]
        grid=[0,355,394,451,484]
        expected=(1008,11816,'2be3940bcd2fc11d99fdbbe8276efd4fcc441065662b8b4f2e257f6d15f7c6fc')
    else:
        a,b,T,L,R=map(Q,['.525063','.554793','.4761','.2721','.4291'])
        knots=[a,b]
        grid=[0,3250,3550,4190,4550,4761]
        expected=(7560,102648,'fc94c67852575fed6761607790ea4dcd0f772a821a33b70c203a64fc9a0a6ef0')
    cap(d,a,b,T)
    assert d*a*L>=1 and d*(d-1)*b*R<=2*(d-2) and L<R<=T<Q(1,2)
    params=polygon(knots,lambda x:beta_curve(d,x),lambda x:(d*x-2)/(d-3))
    params=[params[0],params[-1],*params[1:-1]]
    grid=[T*x/grid[-1] for x in grid]
    curve=lambda g:polygon(g,lambda t:t/(1-2*t),lambda t:(1-2*t)**-2)
    common=curve(grid)
    special=curve(sorted({L,*(t for t in grid if t<L)}))
    if R<T:special+=curve(sorted({R,*(t for t in grid if t>R)}))
    assert common[0]==special[0]==(0,0)
    profiles=sorted({tuple(sorted([*v,s])) for v in combinations_with_replacement(common[1:],d-1)
                     for s in special[1:]})
    src=Path(__file__).resolve().parent/'laws'/f'low_exact_d{d}_n12_to_inf_1.jsonl.gz'
    data=src.read_bytes()
    lines=gzip.decompress(data).splitlines()
    assert len(lines)==len(profiles)*len(params)
    pairs=0
    atoms=0
    for line,(v,(x,z)) in zip(lines,product(profiles,params),strict=True):
        coords=sorted(set(v))
        group=[coords.index(t) for t in v]
        sizes=[v.count(t) for t in coords]
        den,weights=json.loads(line)
        assert type(den)==int and den>0 and sum(w for i,w in weights)==den
        raw=[[0]*d for _ in range(d)]
        for i,w in weights:
            assert type(i)==type(w)==int and i>=0 and w>0
            count=[]
            for m in reversed(sizes):
                i,r=divmod(i,m+1)
                count.insert(0,r)
            assert i==0 and sum(count)<=12
            atoms+=1
            for j,g in enumerate(group):
                raw[j][j]+=w*count[g]
                for k in range(j):
                    h=group[k]
                    raw[j][k]+=w*count[g]*(count[h]-(g==h))
        for j,(t,f) in enumerate(v):
            m=sizes[group[j]]
            assert Q(raw[j][j],den*m)==((2*x-z)*t+z*f)/2
            for k in range(j):
                u,h=v[k]
                r=sizes[group[k]]-(group[j]==group[k])
                assert Q(raw[j][k],den*m*r)==z*(t*h+u*f)/2
                pairs+=1
    assert (len(lines),atoms,sha256(data).hexdigest())==expected
    print('PASS d =',d,'profiles',len(profiles),'laws',len(lines),'atoms',atoms,
          'labelled off-diagonal equations',pairs)


def algebra():
    # Exact rectangular interpolation tests: degree <= 2 in b, <= 1 in e
    # for the squared-difference identity. Check the Jensen quotient by
    # clearing rational denominators at more nodes than its degree.
    for d,A,B,D,K0 in ((4,1,4,8,6),(5,1,2,5,4)):
        for e in (Q(0),Q(1,12)):
            K=K0-e
            for b in map(Q,range(3)):
                gap=4*D*(K*b-A)-(D*b+B)**2
                assert gap==(-32 if d==4 else -20)*(beta_curve(d,b)-(2-e)*b+1)
            for a in (Q(2)-Q(1,i) for i in range(13,21)):
                s=d*a/(d-2*a)
                u=a+(2*a-3)*s
                assert (u+2*a-4)*a*(K*a-D)==(A*a*a+B*a-D)*((2-e)*u-2*e*a)
    b=Q(507,1000)
    assert beta_curve(5,b)>Q(14,1000)==2*b-1
    assert (1-b)/(2*(1-b)+Q(14,1000)*Q(19,24))<Q(495,1000)
    # Exact interpolation in s_i,s_0, x, t, L, 1/n and (n-2) is not needed
    # here. The exchange expression follows directly by eliminating s_i.
    for n in (12,19,1000):
        for t in (Q(1,5),Q(51,100),Q(5,4)):
            for x in (Q(3,5),Q(7,8)):
                A=(2-Q(1,n))*x-1
                L=n-3*t
                s0,s=Q(3,10),Q(1,32)
                F=A*t*t-(1-2*t)*s
                cross=A*L*t+s*L+s0*t
                upper=s/t-s0/L+2*(x*L+s0-cross+(n-2)*F/2)/L
                assert upper==2*x-A*t+(1-2*t)*s0/L-(1/t-(n-2)/L)*F
    print('PASS d=4,5 Jensen identities, d=5 cap and exchange substitutions')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    algebra()
    recheck(6)
    recheck(7)
