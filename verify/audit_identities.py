"""Exact, stand-alone consistency checks for algebra used in the analytic notes.

These rational tests do not certify limiting estimates or any continuous domain.
No solver, external data, or imports from the certificate generators are used.
"""
from fractions import Fraction as F
from itertools import permutations, combinations, product
from math import floor, isqrt
from random import Random


def phi(x):
    u=x-floor(x)
    return u*(1-u)


def branch_identities():
    trials=0
    for n in range(3,27):
        onset=n-1+max(p+isqrt((n-1)*p*(n-p)) for p in range(2,n))
        for d in sorted(set([2*n,2*n+1,onset,onset+1,2*onset+3])):
            for p in range(2,n+1):
                j=p-1
                D=d-2*j-1
                delta=F(j*p,d*D)
                for b in (F(d+1-n,d),F(13,17),F(2,3)):
                    s=b*j/D
                    S=b*(d-1)/D
                    alpha=1+b/n
                    k=2*b-alpha
                    # The exact polynomial whose smaller zero gives the branch.
                    A=d*d*j*n
                    B=-d*p*(2*n*(d-p)-D)
                    C=n*p*(d-p)*(d-p+1)
                    disc=delta*k-(s-delta)**2
                    assert disc==-F(j,n*d*d*D*D)*(A*b*b+B*b+C)
                    assert B*B-4*A*C==d*d*p*D*(4*n*(d-p)*(n-p)+p*D)
                    assert -F(B,2*A)==F(p*(2*n*(d-p)-D),2*d*n*j)
                    if b==F(d+1-n,d):
                        assert disc==F(j*(n-p),n*d*d*D*D)*((d+1-n-p)**2-(n-1)*p*(n-p))
                    t=F(n,2*d+3)
                    T=d*t
                    P=d*(b*t+k*t*t/(1-2*t))
                    V=b*T*(1-T/n)-(T-P)**2
                    z=(2*S-alpha)*t*t-2*(s+delta)*t+delta
                    assert V+(P-j-F(1,2))**2-F(1,4)==D*(P-d*(S*t-delta))
                    assert P-d*(S*t-delta)==d*z/(1-2*t)
                    assert (2*S-alpha)*z-((2*S-alpha)*t-(s+delta))**2==disc
                    trials+=1
    print('PASS branch, crossing and homogeneous variance identities',trials,flush=True)


def waterfill_identities():
    rng=Random(334617)
    count=0
    for n in (4,5,7,9,13,27,51,131):
        for _ in range(10):
            b=F(rng.randrange(65,98),100)
            eta=1-b
            u=1-b/n
            k=u-2*eta
            theta=eta/u
            cap=2*theta*(1-theta)
            assert (1-2*cap)==(1-2*theta)**2
            assert u*cap-eta==k*theta
            t=[theta*F(rng.randrange(1,33),32)for _ in range(n+1)]
            p=[b*x+k*x*x/(1-2*x) for x in t]
            T=sum(t)
            P=sum(p)
            A=n-T
            H=T-P
            sigma=H/A
            v=u+2*sigma
            tau=(eta+sigma)/v
            assert A>0 and sigma>=0 and tau>=theta
            assert tau-theta==k*sigma/(u*v)
            g=[(eta-u*x)/(1-2*x) for x in t]
            assert p==[x*(1-y)for x,y in zip(t,g)]
            bar=T/len(t)
            P0=len(t)*(b*bar+k*bar*bar/(1-2*bar))
            assert P-P0==k*sum((x-bar)**2/(1-2*x)for x in t)/(1-2*bar)**2
            assert H==sum(x*y for x,y in zip(t,g))
            V=b*T*(1-T/n)-H*H
            # Reconstruct every raw pair using two independent formulas.
            cov=[[b*t[i]*(i==j)-b*t[i]*t[j]/n-t[i]*t[j]*g[i]*g[j]
                  for j in range(len(t))] for i in range(len(t))]
            assert sum(map(sum,cov))==V
            for i,x in enumerate(t):
                assert cov[i][i]==p[i]*(1-p[i])
                assert sum(cov[i])/p[i]==(b*(1-T/n)-H*g[i])/(1-g[i])
            for i,j in combinations(range(len(t)),2):
                x,y=t[i],t[j]
                U=cov[i][j]+p[i]*p[j]
                assert U==k*x*y*(1/(1-2*x)+1/(1-2*y))/2
                assert p[i]+p[j]-2*U==b*(x+y)+k*(x-y)**2/((1-2*x)*(1-2*y))
            R=n-P
            R2=V+R*R
            assert R2==b*A+v*A*A
            assert R2-R==v*A*(A-tau)
            assert R-(R2-R)/(A/tau-1)==b*A
            second=sum(x*y*y for x,y in zip(t,g))
            spectral=(second+H*H/A)/b
            assert spectral==(sum(x*(y+sigma)**2 for x,y in zip(t,g))-n*sigma**2)/b
            assert (1-T/n)*(1-second/b)-H*H/(b*n)==(1-T/n)*(1-spectral)
            assert b*T*(1-T/n)*(1-spectral)==V-(1-T/n)*(T*second-H*H)
            count+=1
    print('PASS raw low pairs, anchor, Jensen gap and spectral determinant',count,flush=True)


def four_distinct():
    # Verify the centering step and the full restricted mixed-difference sum.
    rng=Random(27419)
    trials=0
    for m in range(4,12):
        p=[F(rng.randrange(1,35),100) for i in range(m)]
        P=sum(p)
        for _ in range(5):
            q=[[F(0)for i in range(m)]for j in range(m)]
            for i,j in combinations(range(m),2):
                q[i][j]=q[j][i]=F(rng.randrange(-13,21),rng.randrange(1,10))
            g=[sum(y*w for y,w in zip(row,p))for row in q]
            s=sum(p[i]*g[i]/(P-2*p[i]) for i in range(m))/(1+sum(v/(P-2*v)for v in p))
            u=[(x-s)/(P-2*v)for x,v in zip(g,p)]
            z=[[q[i][j]-u[i]-u[j] if i!=j else F(0) for j in range(m)]for i in range(m)]
            assert all(sum(v*y for v,y in zip(p,row))==0 for row in z)
            for i,j in permutations(range(m),2):
                rest=[a for a in range(m)if a!=i and a!=j]
                R=P-p[i]-p[j]
                direct=sum(p[k]*p[l]*(q[i][j]-q[i][l]-q[k][j]+q[k][l])
                           for k,l in permutations(rest,2))
                middle=sum(p[l]**2*(z[i][l]+z[j][l])for l in rest)
                factor=R*R-sum(p[l]**2 for l in rest)+R*(p[i]+p[j])+2*p[i]*p[j]
                assert direct==factor*z[i][j]+middle
                trials+=1
    print('PASS weighted four-distinct-label correction',trials,flush=True)


def increments():
    trials=0
    for i in range(-12,13):
        if not i:continue
        f=F(i,24)
        for u in (F(z,17)for z in range(-112,113)):
            x=f+u
            assert x*x+phi(x)<=f*f+phi(f)+(1 if f>0 else -1)*u+u*u/(2*abs(f))
            trials+=1
    # Formula (9) conditional on each value of the two colours and q.
    for r in range(2,8):
        for q in range(-r,r+1):
            for i,j in product(('B','C'),repeat=2):
                pool=range(r)
                subs=list(combinations(pool,abs(q)))
                def contains(label,colour,sub):
                    if q<=0:return colour=='B' and label not in sub
                    return colour=='B' or label in sub
                both=F(sum(contains(0,i,s) and contains(1,j,s)for s in subs),len(subs))
                if i==j=='B':
                    m=max(-q,0)
                    assert both==1-F(2*m,r)+F(m*(m-1),r*(r-1))
                elif i==j=='C':
                    m=max(q,0)
                    assert both==F(m*(m-1),r*(r-1))
                else:
                    assert both*F(r,r-1)==F(max(q,0),r-1)
                trials+=1
    print('PASS integer increment envelope and two-colour updates',trials,flush=True)


def tests():
    if not __debug__:raise RuntimeError('Run without -O or PYTHONOPTIMIZE')
    branch_identities()
    waterfill_identities()
    four_distinct()
    increments()


if __name__=='__main__':tests()
