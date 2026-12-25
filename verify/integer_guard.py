"""Exact residual check for the two adjacent integer projection inequalities."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from itertools import product, combinations


@lru_cache(8000)
def lower(d,top,q):
    # beta is nondecreasing in q = 1/n, throughout 0<=q<=1/p.
    m,n=q.numerator,q.denominator
    result=0
    scale=10**11
    for p in range(2,min(top,d//2)+1):
        D=d-2*p+1
        assert D>=1 and n>=p*m
        disc=p*D*(4*n*(d-p)*(n-p*m)+p*D*m*m)
        s=isqrt(disc*scale**2-1)+1
        result=max(result,(p*(2*n*(d-p)-D*m)*scale-s)//(2*d*n*(p-1)))
    return F(result,scale)


def bound(d,p,q,r,depth=0):
    b=lower(d,p,q)
    if 2*p<=d:
        mid=F(p,2*d*(p-1))*(2*(d-p)-(d-2*p+1)*r)
        b=max(b,mid)
    if b>=1:return 1,0,depth
    least=F(2*p-3,2)
    top=d*(1-b)/(1-b*r)
    if top<=least:return 1,0,depth
    def verify(l,h,step):
        margin=b*min(l*(1-l*r),h*(1-h*r))-F(1,4)
        if margin<0:return 0
        H=min(h-least,h*(1-b-(1-b*r)*l/d)/(1-2*l/d))
        if H**2<=margin:return 1
        if step>=9:return 0
        m=(l+h)/2
        left=verify(l,m,step+1)
        if left:
            right=verify(m,h,step+1)
            if right:return left+right
        return 0
    if 2*b>1+b*r:
        size=verify(least,top,0)
        if size:return 1,size,depth
    if depth==16:
        raise AssertionError((d,p,q,r,b,least,top))
    m=(q+r)/2
    l=bound(d,p,q,m,depth+1)
    h=bound(d,p,m,r,depth+1)
    return l[0]+h[0],l[1]+h[1],max(l[2],h[2])


def four_labels():
    """Nonnegative degree <=2 functions on the four-cube, by exact elimination."""
    from math import prod,gcd
    cube=list(product(range(2),repeat=4))
    signs=[[1-2*x for x in y] for y in cube]
    M=[[prod(s)*v for v in s+[1]] for s in signs]
    def primitive(v):
        c=gcd(*v)
        return tuple(x//c for x in v) if c else None
    known=set()
    for w in product((-1,0,1),repeat=4):
        for j in range(-4,5):
            z=[sum(u*v for u,v in zip(y,w))-j for y in cube]
            known.add(primitive([x*(x-1) for x in z]))
    rays=set()
    count=0
    for I in combinations(range(16),6):
        count+=1
        mat=[[M[i][j] for i in I] for j in range(5)]
        piv=[]
        for c in range(6):
            p=len(piv)
            k=next((k for k in range(p,5) if mat[k][c]),None)
            if k is None:continue
            mat[k],mat[p]=mat[p],mat[k]
            for row in range(5):
                if row==p or not mat[row][c]:continue
                a,z=mat[p][c],mat[row][c]
                mat[row]=[a*x-z*y for x,y in zip(mat[row],mat[p])]
            piv.append(c)
        if len(piv)!=5:continue
        free,=set(range(6))-set(piv)
        v=[0]*16
        v[I[free]]=prod(abs(row[c]) for c,row in zip(piv,mat))
        for c,row in zip(piv,mat):
            v[I[c]]=-row[free]*v[I[free]]//row[c]
        if min(v)<0:continue
        assert max(v)>0
        assert all(sum(M[i][j]*v[i] for i in I)==0 for j in range(5))
        q=primitive(v)
        assert q in known
        rays.add(q)
    assert count==8008 and len(rays)==56
    print('PASS four-label nonnegative quadratic rays',len(rays),'bases checked',count,flush=True)


def tests(stop=1344):
    if not __debug__:raise RuntimeError('Run without -O')
    four_labels()
    total=skipped=boxes=segments=depth=0
    for d in range(5,stop):
        first=max(3,(d+4)//5+1)
        count=d//2+2-first
        total+=count
        q=F(1,max(4,first))
        b=lower(d,first,F(0))
        if d*(1-b)<=F(2*first-3,2)*(1-b*q):
            skipped+=count
            continue
        for p in range(first,d//2+2):
            r=F(1,max(p,4))
            if d*(1-b)<=F(2*p-3,2)*(1-b*r):
                skipped+=d//2+2-p
                break
            a,z,k=bound(d,p,F(0),r)
            boxes+=a
            segments+=z
            depth=max(depth,k)
    print('PASS integer projection edge guard',total,'pairs',skipped,'range exclusions',
          boxes,'q intervals',segments,'variance intervals','q depth',depth,flush=True)


if __name__=='__main__':tests()
