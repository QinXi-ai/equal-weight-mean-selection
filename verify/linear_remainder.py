"""Rational identity checks for the sharpening. Large-n inequalities are in the proof."""
from two_choices import node, sub, add, mul, vec, avg, outer, matrix, accumulate
from fractions import Fraction as F
from itertools import combinations
from math import comb

def knots(k):
    return sorted(F(1,2)+sgn*F(1,2**r) for sgn in (-1,1) for r in range(1,k+1))
def mesh(k,m,n):
    x=knots(k)
    assert x[0]==0 and x[-1]==1 and len(x)==2*k
    e=F(1,2**(k-1))
    theta=F(n,m);rho=F(n,m-n)
    assert theta<=2*e
    for l,j in zip(x,x[1:]):
        y,D=node(m,n,l,j)
        v=1-theta*(l+j);q=(l+j)/2;h=j-l
        assert y==q-theta*(l*(1-l)+j*(1-j))/(2*v)
        assert F(1,8)<=q<=F(7,8)
        if q==F(1,2):assert h==e
        else:assert 3*h==2*abs(q-F(1,2))
        W=y*(1-y)
        assert D*D/W<=W+3*(D-W)
        assert (y-F(1,2))**2>=(q-F(1,2))**2/2-(y-q)**2
        assert F(1,10)<=y<=F(9,10)
        assert D*D/W<=F(1,4)+12*e*e
    return len(x)-1

def audit_pair(m,n,candidates,i,j,cut):
    """Unmerged three-cell probabilities, including two coincident high choices."""
    pts=knots(3)
    t=F(n-2,m-2);u=1-t
    base=[];D=[];A=[];W=[]
    for z,pair in enumerate(candidates):
        y,d=node(m,n,pts[z],pts[z+1])
        base.append((y,(1-y)/2,(1-y)/2))
        D.append(d)
        row=(d/2,-(1-y+d)/4,(1-y-d)/4)
        A.append([row,(row[0],row[2],row[1])])
        W.append([])
        for g in pair:
            pos=[l for l,arr in enumerate(candidates) if l!=z and g in arr]+[g]
            if len(pos)<=cut:pos=[g]
            W[z].append(tuple(F(int(k in pos),len(pos))for k in range(m)))
    r=(F(1),F(-1,2),F(-1,2))
    v=F(n,m-n)**2*D[i]*D[j]
    count=comb(m-2,n-2)
    good=0;loss=0
    Fij=matrix(3);unclipped=matrix(3)
    for k in (0,1):
        a,b=W[i][k],W[j][k]
        if a[j]:
            cell=candidates[j].index(candidates[i][k])
            outer(Fij,A[i][k],sub(vec(cell+1,3),base[j]),a[j])
        if b[i]:
            cell=candidates[i].index(candidates[j][k])
            outer(Fij,sub(vec(cell+1,3),base[i]),A[j][k],b[i])
        for l in (0,1):
            w=W[j][l]
            ll=a[j]*w[i]+t/u*((m-2)*sum(x*y for x,y in zip(a,w))-(1-a[j])*(1-w[i]))/(m-3)
            outer(Fij,A[i][k],A[j][l],-ll)
            outer(unclipped,A[i][k],A[j][l],ll)
    test=matrix(3);total=matrix(3)
    for S0 in combinations([z for z in range(m)if z not in (i,j)],n-2):
        S=(i,j)+S0
        p=[];keep=[]
        for z in (i,j):
            b=base[z]
            for a in (0,1):
                L=(sum(W[z][a][l] for l in S)-t)/u
                b=add(b,A[z][a],L)
            assert min(b)>=0 and sum(b)==1
            e=min(x/y for x,y in zip(b,base[z]))
            assert 0<=e<=1
            if e<1:
                replacement=mul(sub(b,mul(base[z],e)),1/(1-e))
                assert min(replacement)>=0 and sum(replacement)==1
                assert add(mul(base[z],e),replacement,1-e)==b
            else:assert b==base[z]
            p.append(b);keep.append(e)
        outer(test,sub(p[0],base[i]),sub(p[1],base[j]),F(1,count))
        scale=keep[0]*keep[1]
        loss+=1-scale
        outer(total,r,r,-v*scale/count)
        good+=int(all(min(row)>0 for row in p))
    assert test==unclipped and good>0
    prob=F(good,count)
    G=matrix(3)
    accumulate(G,Fij,1/prob)
    outer(G,r,r,-v*loss/count/prob)
    assert all(sum(row)==0 for row in G) and all(sum(row)==0 for row in zip(*G))
    accumulate(total,G,prob)
    outer(Fij,r,r,-v)
    assert total==Fij
    return count
def tests():
    if not __debug__:raise RuntimeError('Run without -O')
    kount=0
    for k in range(6,40):
        n=4**(k-1)
        for m in (n*2**(k-2),n*(2**(k-2)+10),n*n+1):
            kount+=mesh(k,m,n)
    samples=0
    for cand in [[(4,4),(4,4),(4,5),(5,6)],[(4,5),(5,6),(4,6),(5,5)],[(4,4)]*4]:
        for cut in (0,2,4):
            for i,j in combinations(range(4),2):
                samples+=audit_pair(9,4,cand,i,j,cut)
    print('PASS dyadic nodes',kount,'conditional subset cases',samples,flush=True)
if __name__=='__main__':tests()
