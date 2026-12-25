"""Exact diagnostics for the fixed-cardinality joint law and the splitting test."""
from fractions import Fraction as F
from itertools import combinations
from math import comb
from random import Random


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def mat(Q,x):
    return [dot(v,x)for v in Q]


def diagonal_free(A,a,Q):
    t=[A-2*v for v in a]
    u=mat(Q,a)
    c=-sum(v*w/g for v,w,g in zip(a,u,t))/(1+sum(v/g for v,g in zip(a,t)))
    v=[(-w-c)/g for w,g in zip(u,t)]
    assert dot(v,a)==c
    G=[[q+(v[i]+v[j])*(i!=j)for j,q in enumerate(row)]for i,row in enumerate(Q)]
    assert not any(mat(G,a))
    return v,G


def projection_test():
    rng=Random(443)
    tests=0
    for d in range(3,13):
        for _ in range(12):
            a=[F(rng.randrange(10,20),17)for _ in range(d)]
            A=sum(a)
            t=[A-2*y for y in a]
            u=[x/y for x,y in zip(a,t)]
            h=1+sum(u)
            z=[(x+y/A)/h for x,y in zip(u,a)]
            assert min(t)>0 and min(z)>0 and sum(z)==1
            rate=[F(rng.randrange(-99,100),100)for _ in a]
            Q=[[F(0)]*d for _ in range(d)]
            for i,j in combinations(range(d),2):Q[i][j]=Q[j][i]=F(rng.randrange(-10,11))
            g,G=diagonal_free(A,a,Q)
            v=[F(rng.randrange(-20,21))for _ in a[1:]]
            v.append(-sum(v))
            s=dot(rate,v)/h
            r=[c*x for c,x in zip(rate,v)]
            J=[x-y*s for x,y in zip(r,u)]
            B=[x-w*sum(r)for x,w in zip(r,z)]
            assert sum(J)==s and sum(B)==0
            assert all(x-y*s/A==w for x,y,w in zip(J,a,B))
            assert dot(J,mat(G,J))==dot(B,mat(G,B))
            norm=lambda q:sum(x*x/y for x,y in zip(q,z))
            assert norm(B)+sum(r)**2==norm(r)
            assert norm(B)<=max(x*x for x in rate)*norm(v)
            for i in range(d):
                e=[(i==j)-x/A for j,x in enumerate(a)]
                assert sum(e)==0 and dot(e,mat(G,e))==0
            tests+=1
    print('PASS diagonal elimination, projected derivative and exact contraction',tests,flush=True)


def boundary_test():
    tried=atoms=0
    for k in range(2,7):
        for r in range(k,2*k+3):
            for f in (F(0),F(1,7),F(1,2),F(5,6)):
                gamma=k/(r+f)
                lam=(k-1)/(k-gamma)
                q=gamma*(1+f)/2
                w=lam*q*gamma*f
                if 1-2*q+w<0 or (r==k and 1-2*q+w):continue
                small=[gamma/2,gamma*f/2] if f else [gamma/2]
                p=[gamma]*(r-1)+[q]+small
                a=[F(0)]*(r-1)+[gamma-q]+small
                assert sum(p)==k and sum(a)==gamma
                assert all(c*(gamma-c)==b*(gamma-b)for b,c in zip(p,a))
                means=[0]*len(p)
                pairs={(i,j):0 for i,j in combinations(range(len(p)),2)}
                for I,J,prob in [(0,0,1-2*q+w),(0,1,q-w),(1,0,q-w),(1,1,w)]:
                    if not prob:continue
                    assert prob>0 and 0<=k-I-J<=r-1
                    size=k-I-J
                    for target in range(len(small))if I else [None]:
                        weight=prob/comb(r-1,size)*(small[target]/q if I else 1)
                        for s in combinations(range(r-1),size):
                            t=s+((r-1,)if J else ())+((r+target,)if I else ())
                            assert len(t)==k
                            for i in t:means[i]+=weight
                            for i,j in combinations(t,2):pairs[i,j]+=weight
                            atoms+=1
                assert means==p
                for (i,j),v in pairs.items():
                    assert v==lam*(p[i]*p[j]-a[i]*a[j])
                tried+=1
    print('PASS fixed-size boundary laws',tried,'atoms',atoms,flush=True)


def threshold_test():
    from audit_projections import beta_upper
    counts=0
    for n in range(4,19):
        for d in (4,6,8,12,19,22,30,44,128,300):
            b=beta_upper(d,n)
            alpha=1+b/n
            gamma=alpha-b
            tau=gamma/alpha
            lam=1/alpha
            theta=(1-b)/(1-b/n)
            assert lam==(n-1)/(n-gamma)
            assert b>gamma and theta<tau<F(1,2)
            assert gamma<=F(4,7) and n*gamma>b
            r=n//gamma
            f=n/gamma-r
            q=gamma*(1+f)/2
            assert r>=n+1 and 1-2*q+lam*q*gamma*f>=F(5,49)
            sample=[tau*F(j,8)for j in range(9)]+[theta]
            k=2*b-alpha
            p=[b*t+k*t*t/(1-2*t)for t in sample]
            a=[alpha*t-y for t,y in zip(sample,p)]
            assert min(a)==0 and max(a)<b/2
            assert all(c*(b-c)==y*(gamma-y)for y,c in zip(p,a))
            for i,j in combinations(range(len(p)),2):
                x,y=sample[i],sample[j]
                assert lam*(p[i]*p[j]-a[i]*a[j])==k*x*y*(1-x-y)/((1-2*x)*(1-2*y))
                counts+=1
    print('PASS threshold factorization up to the larger cutoff',counts,flush=True)


def tests():
    if not __debug__:raise RuntimeError('Run without -O')
    projection_test()
    boundary_test()
    threshold_test()


if __name__=='__main__':tests()
