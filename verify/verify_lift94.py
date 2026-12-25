"""Exact replay of the degree-seven Bernstein lift in C(9,4).
Only Python standard library. All arithmetic in the checks is integral/rational.
The nonnegative weights may include slack columns for within-group factorials.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement as multisets
from pathlib import Path
from collections import Counter
from verify_tail94 import G,hull,grouped,U
import gzip,json

ART=Path(__file__).resolve().parent/'lift94_laws.jsonl.gz'
DEG=7

def partitions(total,slots,minimum=1):
    if slots==1:
        if total>=minimum:yield (total,)
        return
    for a in range(minimum,total//slots+1):
        for v in partitions(total-a,slots-1,a):
            yield (a,)+v

@lru_cache(None)
def system(k,l):
    # Low labels are binary. Each high group total is in 0..4.
    groups=k+l
    lows=len(k)
    atoms=tuple(a for a in grouped(k+(4,)*len(l)) if sum(a)==4)
    rows=[[1]*len(atoms)]
    rows.extend([a[i]for a in atoms]for i in range(len(groups)))
    for i,h in enumerate(groups):
        for j in range(i,len(groups)):
            if i==j and i<lows and h==1:continue
            rows.append([a[i]*(a[j]-(i==j))for a in atoms])
    slack=0
    for i,h in enumerate(groups):
        if i<lows or h<2:continue
        # Minimum factorial sum for a group of size h at integer total a[i].
        row=[]
        for a in atoms:
            q,r=divmod(a[i],h)
            row.append((h-r)*q*(q-1)+r*(q+1)*q)
        for v in rows:v.append(0)
        rows.append(row+[0]*slack+[1])
        slack+=1
    return tuple(map(tuple,rows)),len(atoms)

def problem(prof,parts,degree=DEG):
    # Variables u and v are the aggregate residual masses X and Z in the note.
    assert sum(parts)==degree and len(parts)>=2
    lo=Counter(pair for pair in prof if pair!=(0,0))
    hi=Counter(parts)
    k,l=tuple(lo.values()),tuple(hi.values())
    x=tuple(t for t,z in lo)
    z=tuple(s for t,s in lo)
    r=tuple(hi)
    a=len(k)
    h=k+l
    u=4-sum(t for t,s in prof)-U*len(parts)
    v=20-sum(s for t,s in prof)-2*len(parts)
    e=[x[i]*z[i]+(x[i]-z[i])/2 for i in range(a)]
    q=u*v-sum(c*w for c,w in zip(k,e))
    w=[F(c,degree) for c in r]
    def second(i,j,same=False):
        return F(r[i]*(r[j]-same),degree*(degree-1))
    # Means and individual diagonal factorial moments.
    mu=[(7*t+s)/12 for t,s in lo]+[U+(7*u+v)*p/12 for p in w]
    diag=[F(0)]*a+[( (F(5,2)*u-v/10)*p+q*second(i,i,True))/6 for i,p in enumerate(w)]
    def cross(i,j):
        if j<a:
            return (x[i]*z[j]+x[j]*z[i])/12
        j-=a
        if i<a:
            return (2*x[i]+U*z[i]+(x[i]*v+u*z[i]+2*e[i])*w[j])/12
        i-=a
        return (F(4,5)+(u+v/5)*(w[i]+w[j])+q*second(i,j))/6
    Y=[F(1)]+[n*p for n,p in zip(h,mu)]
    for i,n in enumerate(h):
        for j in range(i,len(h)):
            if j==i and i<a and n==1:continue
            f=cross(i,j) if i!=j or n>1 else F(0)
            assert f>=0
            Y.append(n*(h[j]-(i==j))*f+(i==j)*n*diag[i])
    Y.extend(h[i]*diag[i] for i in range(a,len(h)) if h[i]>1)
    assert all(isinstance(y,F) and y>=0 for y in Y)
    A,count=system(k,l)
    assert len(A)==len(Y)
    return A,Y,count

def tasks():
    nodes=hull(G)
    # A coefficient with one active high is a tail94 outer case (there is at
    # least one other high at (2/5,2)). Zeros in the multi-index may always
    # be transferred to the low group at (2/5,2).
    for L in range(2,DEG+1):
        for prof in multisets(nodes,10-L):
            for parts in partitions(DEG,L):
                yield L,prof,parts,problem(prof,parts)

def replay():
    if not __debug__:raise RuntimeError("Run without -O")
    totals=Counter()
    entries=0
    with gzip.open(ART,'rt',encoding='ascii') as f:
        for L,prof,r,(A,Y,N) in tasks():
            line=f.readline()
            assert line
            den,pairs=json.loads(line)
            assert type(den)==int and den>0
            assert all(type(i)==type(w)==int and 0<=i<len(A[0]) and w>0 for i,w in pairs)
            for row,y in zip(A,Y):
                assert sum(row[i]*c for i,c in pairs)==den*y,(L,prof,r)
            totals[L]+=1
            entries+=sum(i<N for i,w in pairs)
        assert not f.read()
    print('PASS lift, exact degree',DEG,dict(totals),'total laws',sum(totals.values()),'positive atoms',entries)

if __name__=='__main__':replay()
