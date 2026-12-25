"""Exact differential identities and boundary moments for RANK_ONE_ZH."""
from fractions import Fraction as F
from random import Random
from itertools import combinations
from audit_fixed_size import mat,dot

C=F(24,25)


def differential():
    rng=Random(118239)
    count=0
    for m in range(3,11):
        for _ in range(12):
            # Parameterize the identity surface directly: choose p,a first.
            # Scaling by a common radical would spoil rationality. Instead, set
            # the positive reserve c=A*(A-sum(h*a)) to its resulting value.
            A=F(rng.randint(101,119),100)
            p=[F(rng.randint(12,89),100)for i in range(m)]
            a=[F(rng.randint(2,5),100)for i in range(m)]
            h=[A*y/(x*(1-x)+y*y)for x,y in zip(p,a)]
            c=A*(A-dot(h,a))
            assert c>0 and 0<min(h)<=max(h)<=1
            t=[A-2*x*y for x,y in zip(h,a)]
            d=[z*(1-2*x)/w for x,z,w in zip(p,h,t)]
            u=[y/w for y,w in zip(a,t)]
            s=1+c/A**2+dot(h,u)
            z=[(x+y/A)/s for x,y in zip(u,a)]
            assert 0<dot(h,z)<1
            Q=[[F(0)]*m for j in range(m)]
            for i,j in combinations(range(m),2):Q[i][j]=Q[j][i]=F(rng.randint(-10,10),7)
            v=[F(rng.randint(-6,6),13)for i in range(m)]
            r=[x*y for x,y in zip(d,v)]
            f=dot(h,r)/s
            B=[x-y*dot(h,r)for x,y in zip(r,z)]
            da=[x-y*f for x,y in zip(r,u)]
            assert B==[x-y*f/A for x,y in zip(da,a)]
            assert dot(h,da)==(1+c/A**2)*f
            g=[(h[i]*(v[i]**2-da[i]**2)+da[i]*f)/t[i]for i in range(m)]
            df=(2*c*f*f/A**3-2*dot(h,g))/s
            dda=[-2*x-y*df for x,y in zip(g,u)]
            assert dot(h,dda)==(1+c/A**2)*df-2*c*f*f/A**3
            for i in range(m):
                assert t[i]*da[i]+a[i]*f==h[i]*(1-2*p[i])*v[i]
                assert t[i]*dda[i]+a[i]*df+2*f*da[i]-2*h[i]*da[i]**2==-2*h[i]*v[i]**2
            qa=mat(Q,a)
            lam=dot(u,qa)/s
            l=[(x-lam*y)/w for x,y,w in zip(qa,h,t)]
            W=[row.copy()for row in Q]
            for i in range(m):W[i][i]=2*h[i]*l[i]
            assert dot(a,l)==lam*(1+c/A**2)
            assert mat(W,a)==[A*x+lam*y for x,y in zip(l,h)]
            assert dot(a,mat(W,a))==2*A*lam
            assert dot(v,mat(Q,v))-dot(da,mat(Q,da))-dot(dda,qa)==dot(v,mat(W,v))-dot(B,mat(W,B))
            norm=lambda v:sum(x*x*y/w for x,y,w in zip(v,h,z))
            assert norm(B)<=norm(r)<=max(x*x for x in d)*norm(v)
            count+=1
    print('PASS rank one differential and compression identities',count,flush=True)


def boundary():
    S=F(4,25)
    assert (1+S/(1-2*S)+S**2/(1-S))/(1-S)<F(16,9)
    assert F(28,19)**2*(1-C)+C*F(532,557)**2<1
    rng=Random(2839)
    tests=0
    for m in range(1,12):
        for r in range(9):
            p=[F(rng.randint(1,20),13000)for i in range(m)]
            v=[x*rng.choice([-1,1])*F(rng.randint(1,2),2)for x in p]
            P={(i,j):p[i]*p[j]-v[i]*v[j]for i,j in combinations(range(m),2)}
            for i in range(m):P[i,]=p[i]-sum(a for s,a in P.items()if len(s)==2 and i in s)
            P[()]=1-sum(P.values())
            assert min(P.values())>=0 and P[()]>=1-sum(p)
            X={s:(F(0)if len(s)==2 else -v[s[0]]/q if s else sum(v)/q)for s,q in P.items()}
            assert sum(P[s]*x for s,x in X.items())==0
            L2=(1+sum(P[s]*x*x for s,x in X.items()))/P[()]
            assert L2<=F(16,9)
            u=[F(1,3),F(2,7)]
            b=[F(-1,50),F(1,60)]
            y={s:[a+c*x for a,c in zip(u,b)]for s,x in X.items()}
            for i in range(m):
                assert sum(P[s]*x for s,x in X.items()if i in s)==-v[i]
                for k in range(2):
                    assert sum(P[s]*y[s][k]for s in P if i in s)==p[i]*u[k]-v[i]*b[k]
            assert sum(P[s]*y[s][0]*y[s][1]for s in P)-P[()]*L2*b[0]*b[1]==u[0]*u[1]-b[0]*b[1]
            tests+=1
    print('PASS rank one rare boundary, cross and complement moments',tests,flush=True)


def tests():
    if not __debug__:raise RuntimeError('Run without -O')
    import audit_score,rank_reserve
    audit_score.tests()
    differential()
    boundary()
    rank_reserve.tests()


if __name__=='__main__':tests()
