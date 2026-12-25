"""Second derivation in original label coordinates, independent of the coefficient formulas.
Uses no optimization packages, only checks identities for the exact tables.
"""
from fractions import Fraction as R
from functools import lru_cache
from itertools import product
from collections import Counter
import gzip,json
import verify_tail94 as tail
import verify_lift94 as lift

def coefficient(prof,r):
    # Work directly in the field of rationals on individual labels.
    low=tuple(p for p in prof if p!=(0,0))
    a=len(low)
    D=sum(r);m=a+len(r)
    X=[t for t,z in low]+[R(2,5)]*len(r)
    Z=[z/6 for t,z in low]+[R(1,3)]*len(r)
    dx=4-sum(X);dy=R(10,3)-sum(Z)
    v=[0]*a+list(r)
    means=[(R(7,6)*(x+dx*R(c,D))+z+dy*R(c,D))/2 for x,z,c in zip(X,Z,v)]
    # Restore the diagonal deficit of each low label by the rank-one
    # correction in the direction e_i - w. Compute the Bernstein polar form
    # by drawing an ordered distinct pair of slots out of D slots.
    def polar(i,j):
        if i<a and j<a:
            if i==j:return means[i]
            return (X[i]*Z[j]+X[j]*Z[i])/2
        if i>=a and j<a:return polar(j,i)
        def pair(f,g):
            return (f*g+(f*dy*v[j]+g*dx*v[i])/D+
                    dx*dy*R(v[i]*(v[j]-(i==j)),D*(D-1)))
        xy=pair(X[i],Z[j])
        yx=Z[i]*X[j]+(Z[i]*dx*v[j]+X[j]*dy*v[i])/D+dx*dy*R(v[i]*(v[j]-(i==j)),D*(D-1))
        val=(xy+yx)/2
        if i==j:val+=R(2,3)*(X[i]+dx*R(v[i],D))
        if i<a:
            val+=errors[i]*R(v[j],D)
        else:
            val-=error_sum*R(v[i]*(v[j]-(i==j)),D*(D-1))
        return val
    errors=[R(2,3)*X[i]+X[i]*Z[i]-means[i] for i in range(a)]
    error_sum=sum(errors)
    rows=[[polar(i,j) for j in range(m)]for i in range(m)]
    assert sum(means)==4 and all(sum(row)==4*mu for row,mu in zip(rows,means))
    groups=list(Counter(low).values())+list(Counter(r).values())
    offsets=[sum(groups[:i]) for i in range(len(groups))]
    mu=[h*means[i] for i,h in zip(offsets,groups)]
    moments=[]
    for i,h in zip(offsets,groups):
        for j,g in zip(offsets,groups):
            if j<i or j==i and i<a and h==1:continue
            moments.append(sum(rows[s][t]for s in range(i,i+h)for t in range(j,j+g))-(i==j)*h*means[i])
    floors=[h*(rows[i][i]-means[i])for i,h in zip(offsets,groups)if h>1 and i>=a]
    return [R(1)]+mu+moments+floors

def test_lift():
    n=0
    for L,prof,r,(A,Y,N) in lift.tasks():
        assert coefficient(prof,r)==Y,(prof,r)
        n+=1
    print('PASS lift, individual-label polarization and row sums',n,flush=True)

def test_tail():
    n=0
    for kind,prof,(A,Y) in tail.tasks():
        groups=Counter(prof)
        t=[x for x,z in groups]
        s=[z for x,z in groups]
        k=list(groups.values())
        h=[t0-R(1,3) for t0 in t]
        if kind=='outer':mu=[(R(7,6)*x+z/6)/2 for x,z in groups]
        else:mu=[R(5,18)+R(4,3)*v for v in h]
        vals=[R(1)]+[a*x for a,x in zip(k,mu)]
        for i,g in enumerate(k):
            for j in range(i,len(k)):
                for same in ([True,False] if i==j and g>1 else [i==j]):
                    if same:raw=mu[i]
                    else:
                        if kind=='outer':raw=(s[i]*t[j]+s[j]*t[i])/12
                        else:raw=R(1,18)+(h[i]+h[j])/3
                        vals.append(raw*g*(k[j]-(i==j)))
                    gap=R(2,3)*(t[i]*same-t[i]*t[j]/4)-(raw-mu[i]*t[j]-mu[j]*t[i]+t[i]*t[j])
                    expected=(R(3,2)*h[i]*h[j] if kind=='center' else
                              (t[i]*s[i]+(t[i]-s[i])/2)/6 if same else R(0))
                    assert gap==expected
        assert vals==Y
        n+=1
    print('PASS tail, raw moments and matrix gaps',n,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run without -O")
    test_tail()
    test_lift()
