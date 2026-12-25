"""End-to-end fractional check of shifted layers on compressed profiles.

Each residual layer has two exchangeable types. Recover the integer group law
directly by adjacent and extreme rounding, independently of precision bounds.
"""
from collections import defaultdict, Counter
from fractions import Fraction as F
from math import isqrt, floor
from itertools import product
from exceptional import solve, phi
from audit_shared import sparse
from audit_four_layers import bounded_integer
import guard_shifted


def sqlo(x):
    return F(isqrt((x.numerator<<64)//x.denominator),1<<32)


def squared_branch(d,n,p):
    D = d+1-2*p
    assert D>0 and p<=n
    return (p*(2*n*(d-p)-D),p*D*(4*n*(d-p)*(n-p)+p*D),2*d*n*(p-1))


def above(d,n,b):
    assert (2*n-1)*b>=n
    for p in range(2,min(n,d//2)+1):
        y,z,w = squared_branch(d,n,p)
        assert max(0,y*b.denominator-w*b.numerator)**2<=z*b.denominator**2


def adjacent(y):
    a = floor(y)
    for k,v in ((a,a+1-y),(a+1,y-a)):
        if v:
            yield k,v


def positions(q,V,s,h,orient):
    # Give each hidden sign the same choice of extra noise.  All nodes rational.
    noise = sqlo(V)+F(1,1<<32)
    law = []
    for r in [F(0),noise]:
        tab = defaultdict(F)
        for j,z in product((-1,1),repeat=2):
            v = q+orient*h*(j-s)+z*r
            for k,w in adjacent(v):
                tab[j,k] += (1+j*s)*w/4
        assert min(tab.values())>=0 and sum(tab.values())==1
        assert sum(k*w for (j,k),w in tab.items())==q
        for j in (-1,1):
            assert sum(k*w for (i,k),w in tab.items() if i==j)==(
                (1+j*s)*(q+orient*h*(j-s))/2)
        law.append((sum(k*k*w for (j,k),w in tab.items())-q*q,tab))
    (v0,t0),(v1,t1) = law
    assert v0<=V<=v1
    a = F(0) if v0==v1 else (V-v0)/(v1-v0)
    return {(j,k):w for j,k in set(t0)|set(t1)
            if (w:=(1-a)*t0[j,k]+a*t1[j,k])}


def one(d,n,b,t0,exc,spread,out):
    m = len(exc)
    I = list(range(m))
    J = [m,m+1]
    low = I+J
    mult = [1]*m+[(d-m)//2,d-m-(d-m)//2]
    t = [t0*q for q in list(exc)+[1-spread,1+spread]]
    beta = b/n
    u = 1-beta
    eta = 1-b
    g = [(eta-u*a)/(1-2*a) for a in t]
    h = [a*v for a,v in zip(t,g)]
    p = [a-v for a,v in zip(t,h)]
    def total(v,idx=low):
        return sum(mult[i]*v[i] for i in idx)
    T,H,P = total(t),total(h),total(p)
    A = n-T
    sig = H/A
    tau = (eta+sig)/(u+2*sig)
    assert 0<min(t) and max(t)<=tau<A
    G = H/T
    Y = [-H*(a-G) for a in g]
    E = total([a*y*y for a,y in zip(t,Y)])
    def W(i,j):
        return (2*b-1-beta)*t[i]*t[j]*(1/(1-2*t[i])+1/(1-2*t[j]))/2
    def cov(i,j):
        return (p[i] if i==j else W(i,j))-p[i]*p[j]
    def rows(i,idx):
        return sum((mult[j]-int(i==j))*W(i,j) for j in idx)
    V = P+total([rows(i,low) for i in low])-P**2
    assert V==b*T*A/n-H*H and phi(P)<=V<F('10.72')
    assert all(p[i]+rows(i,low)-P*p[i]==t[i]*(V/T+Y[i]) for i in low)
    B = V-F(1,4)+F(7,36000)
    assert B>=0 and E<=F('.768')*b*B
    M = Ec = si = F(0)
    for i in I:
        y = Y[i]+si/(T-M)
        assert y*y>F('.065')**2*max(B,F('.18')**2)
        Ec += (T-M)*t[i]*y*y/(T-M-t[i])
        si += t[i]*Y[i]
        M += t[i]
        assert Ec==sum(t[j]*Y[j]**2 for j in range(i+1))+si*si/(T-M)
        out['peels'] += 1
    rem = [a+si/(T-M) for a in Y]
    assert sum(mult[i]*t[i]*rem[i]**2 for i in J)==E-Ec
    assert all(rem[i]**2<=F('.065')**2*max(B,F('.18')**2) for i in J)
    law = sparse(p,W,m)
    T0 = total(t,J)
    P0 = total(p,J)
    G0 = total(h,J)/T0
    D = u-2*G0
    D1 = D-(eta-G0)/T0
    Tr = sum(mult[i]*rows(i,J) for i in J)
    assert Tr==D1*T0*T0
    mat = [[cov(i,j)for j in I] for i in I]
    Q,Gp,dev,cond = {},{},{},{}
    for x in law:
        v = solve(mat,[x[i]-p[i] for i in I])
        gx = sum(h[i]*v[i]for i in I)
        tx = sum(t[i]*v[i]for i in I)
        cond[x] = {i:p[i]+sum(cov(i,j)*v[j] for j in I) for i in J}
        Q[x] = total(cond[x],J)
        Gp[x] = gx
        dev[x] = Q[x]+sum(x)-P
        assert dev[x]==beta*A*tx-H*gx
    def avg(f):
        return sum(prob*f(x) for x,prob in law.items())
    Wreg = avg(lambda x: dev[x]**2)
    Vp = V-Wreg
    den = b-Ec/H**2
    W0 = Ec/den
    a = si/(T0*den)
    d0 = M/(b*T*T0)+si**2/(b*H**2*T0**2*den)
    assert Vp==(V-W0)/((1+a)**2+d0*(V-W0))
    assert Wreg<=F('1.11')*Ec/b
    assert Tr==avg(lambda x:Q[x]*(Q[x]-1))+Vp
    if Vp<F(1,4):
        out['small'] += 1
        if m:out['small_with_peel'] += 1
        base = {x:max(F(1,5),phi(Q[x])) for x in law}
        z0 = avg(base.get)
        assert z0<=Vp
        Vx = {x:F(1,4)-(F(1,4)-base[x])*(F(1,4)-Vp)/(F(1,4)-z0)for x in law}
    else:
        Vx = dict.fromkeys(law,Vp)
    assert avg(Vx.get)==Vp
    target = D1*(1-avg(lambda x:dev[x]*Gp[x])/H)+Vp/(H*T0*T0)
    mx = {x:(Q[x]/T0**2+D1*(1+Gp[x]))/H for x in law}
    assert target==Tr/(H*T0)-avg(lambda x:(Q[x]-1)*mx[x])
    ax = {x:(1+Q[x]/P0)/2 for x in law}
    R = F('1.07')*D
    q = F('.9969')*sqlo(max(F('.18')**2,B-F('1.11')*Ec/b))
    sx = {x:q*mx[x]/(R*ax[x]) for x in law}
    assert max(map(abs,sx.values()))<1
    span = R*avg(lambda x:ax[x]*(1-sx[x]**2))
    assert abs(target)<=span
    Mlin = [[(1-2*t[i]/T0)*int(i==j)+mult[j]*t[j]/T0 for j in J] for i in J]
    Z = dict(zip(J,solve(Mlin,[rem[i] for i in J])))
    full = low+[m+2]
    goal = [t[i]*mult[i]for i in low]+[A]
    means = [p[i]*mult[i]for i in low]+[n-P]
    first = [F(0)]*len(full)
    second = [[F(0)]*len(full)for _ in full]
    mass = cross = F(0)
    for x,px in law.items():
        out['states']+=1
        part = defaultdict(F)
        for orient in [-1,1]:
            frac = (1+orient*target/span)/2
            for (j,k),prob in positions(Q[x],Vx[x],sx[x],q,orient).items():
                part[j,k] += prob*frac
        assert sum(part.values())==1
        assert sum(w*(k-Q[x])**2 for (j,k),w in part.items())==Vx[x]
        cur = {i:F(0)for i in J}
        mean = F(0)
        for (sign,k),prob in part.items():
            assert k>700 and 0<=n-k-sum(x)<=A/(4*tau)
            ell = T0*R*ax[x]*sign/(q*k)
            mean += prob*k*ell
            cross += px*prob*k*(k-Q[x])*ell
            wi = {i:(ell*Z[i]+(rem[i]-Z[i])/H)/D for i in J}
            def edge(i,j):
                return k*(k-1)*D*t[i]*t[j]*(1+wi[i]+wi[j])/Tr
            i,j = J
            ii = mult[i]*(mult[i]-1)*edge(i,i)
            ij = mult[i]*mult[j]*edge(i,j)
            jj = mult[j]*(mult[j]-1)*edge(j,j)
            assert ii+2*ij+jj==k*(k-1)
            out['layers'] += 1
            for l,w in bounded_integer(max(0,k-mult[j]),min(mult[i],k),(ii+ij)/(k-1),ii).items():
                K = [*x,l,k-l,n-k-sum(x)]
                assert sum(K)==n and min(K)>=0 and w>0 and prob>0
                cur[i]+=l*w*prob
                cur[j]+=(k-l)*w*prob
                weight = px*prob*w
                mass += weight
                out['atoms']+=1
                for a in full:
                    first[a] += weight*K[a]
                    for c in range(a+1):
                        second[a][c] += weight*K[a]*K[c]
        assert mean==T0*mx[x]
        assert all(cur[i]==mult[i]*cond[x][i] for i in J)
    assert mass==1 and cross==T0*target and first==means
    for i in full:
        for j in range(i+1):
            if i in low:
                assert second[i][j]-int(i==j)*means[i]==(
                    mult[i]*(mult[j]-int(i==j))*W(i,j))
            err = second[i][j]-means[i]*goal[j]-means[j]*goal[i]+goal[i]*goal[j]
            assert err==b*(int(i==j)*goal[i]-goal[i]*goal[j]/n)
            out['moments']+=1
    out['profiles']+=1


def audit():
    assert __debug__
    out = Counter()
    for s in (76,80,100,154,252):
        d = (s**3+3*s*s-2)//2
        n = s*s
        b = F(d+1-n,d)
        p = (n+s)//2
        Y,Z,W = squared_branch(d,n,p)
        assert Y-W*b>0 and (Y-W*b)**2==Z and d>=216000
        above(d,n,b)
        for exc in [(),(F(1,2),),(F(3,2),F(2,3)),(F(1,2),F(2),F(3,4))]:
            for j in [0,1,2]:
                one(d,n,b,F(1,s+1),exc,F(j,s),out)
        print('PASS switch profiles',s,dict(out),flush=True)
    for d,n,p,sign in [(216000,5776,2771,1),(220000,5776,2821,1),(216000,7500,2563,-1)]:
        Y,Z,W = squared_branch(d,n,p)
        b = (Y-sqlo(F(Z)))/W
        above(d,n,b)
        for offset in [F(1,5),F(2,5)]:
            for exc in [(),(F(1027,1000),),(F(973,1000),)]:
                one(d,n,b,F(p,d*b+p)+sign*offset/d,exc,F(1,10**7),out)
        print('PASS nearby upper b',d,n,dict(out),flush=True)
    assert out['small_with_peel']>0
    print('PASS original grouped error matrix and within-type factorial moments',dict(out))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    guard_shifted.check()
    audit()
