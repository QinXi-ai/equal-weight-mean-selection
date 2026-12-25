"""Recompute original moments of the residual construction on rational data.

The residual group has two exchangeable classes.  Recover its fixed-size laws
by a one-dimensional integer construction, without invoking an inverse bound.
Additional tests exercise the regression formulas with larger exceptional sets.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from audit_shifted import above, positions, sqlo, squared_branch
from audit_shared import sparse
from audit_four_layers import bounded_integer
from exceptional import solve, phi
import guard_local_mass as constants
import guard_residual as guard


def check_onsets():
    for d,n,p in ((27000,1356,696),(216000,5567,2821)):
        assert 2<=p<=n-1
        assert (n-1)*p*(n-p)>(d-1-(n-1)-p)**2
        # At n-1 even the maximum over real p is too small to reach d.
        assert (n-1)**3 < (2*d-3*(n-1))**2 and 2*d>3*(n-1)
        assert all((n-2)*k*(n-1-k)<=(d-1-(n-2)-k)**2
                   for k in range(2,n-1))
        print("PASS first onset above dimension floor",d,n,p,flush=True)


def envelope_upper(d,n):
    # The error here is explicitly one-sided. We never use this approximation
    # as a sharp upper bound in the general proof.
    def values():
        for p in range(2,min(n,d//2)+1):
            y,z,w = squared_branch(d,n,p)
            yield (y-sqlo(F(z)))/w,p
    b,p = max(values())
    above(d,n,b)
    return b,p


def one(d,n,b,center,exceptional,spread,stats):
    m = len(exceptional)
    I = list(range(m))
    J = [m,m+1]
    low = I+J
    a = (d-m)//2
    cnt = [1]*m+[a,d-m-a]
    t = [center*f for f in [*exceptional,1-spread,1+spread]]
    def total(v,ind=low):
        return sum((cnt[i]*v[i] for i in ind),F(0))
    beta = b/n
    u = 1-beta
    eta = 1-b
    kap = u-2*eta
    g = [(eta-u*x)/(1-2*x) for x in t]
    h = [x*y for x,y in zip(t,g)]
    p = [x-y for x,y in zip(t,h)]
    T,H,P = total(t),total(h),total(p)
    A = n-T
    C = T*A/n
    U = H*H/C
    sig = H/A
    tau = (eta+sig)/(u+2*sig)
    assert 0<min(t) and max(t)<=tau<A
    def edge(i,j):
        return kap*t[i]*t[j]*(1/(1-2*t[i])+1/(1-2*t[j]))/2
    def rows(i,S):
        return sum((cnt[j]-int(i==j))*edge(i,j) for j in S)
    def cov(i,j):
        return (p[i] if i==j else edge(i,j))-p[i]*p[j]
    V = P+sum(cnt[i]*rows(i,low) for i in low)-P*P
    assert V==b*C-H*H and phi(P)<=V<constants.Vmax
    assert T>constants.T and C>constants.C and U>constants.U and H>constants.H
    assert beta+max([x*x for x in g]+[sig*sig])<=constants.pair
    avg = T/d
    star = T*(eta-u*avg)/(1-2*avg)
    dv = star*star-H*H
    B = V-F(1,4)+constants.defect
    assert 0<=dv<=B and V>=phi(P)+(1-1/(2*H))*dv
    G = H/T
    Y = [-H*(x-G) for x in g]
    assert total([x*y for x,y in zip(t,Y)])==0
    assert all(p[i]+rows(i,low)-P*p[i]==t[i]*(V/T+Y[i]) for i in low)
    E = total([x*y*y for x,y in zip(t,Y)])
    assert E<=constants.e*U*B
    q = H*(star-H)/T
    alpha = H*(eta-G)/U
    assert 0<=q<=B/(2*T)
    weight = [t[i]*(Y[i]+q)**2 for i in low]
    assert total([weight[i]*(1+(U-Y[i])/(alpha*U+Y[i])) for i in low])==(
            (1+alpha)*U*H*(star-H))
    slack = 3*V-4*E/U
    assert slack>=0
    assert max(0,alpha-F(1,2))**2*U*T <= F(9,4)*slack
    # Test the needed peak hypothesis on these profiles directly.
    assert V+slack<constants.Vmax*(1+constants.down(slack/(U*T)))**2
    assert slack<=guard.peak(B)
    M = si = Ec = F(0)
    bp = max(B,constants.f0**2)
    def threshold():
        return constants.cut*(1-constants.fall*Ec/(U*B))
    for i in I:
        yi = Y[i]+si/(T-M)
        assert yi**2>threshold()**2*bp,(d,n,exceptional,spread,i,'peel')
        Ec += t[i]*yi**2*(T-M)/(T-M-t[i])
        si += t[i]*Y[i]
        M += t[i]
        assert Ec==sum(t[l]*Y[l]**2 for l in range(i+1))+si**2/(T-M)
        assert M<=U*guard.mass(B,Ec/(U*B))
        stats['peels']+=1
    T0 = T-M
    y = Ec/(U*B)
    z = (E-Ec)/(U*B)
    rem = [v+si/T0 for v in Y]
    assert total([x*v**2 for x,v in zip(t,rem)],J)==E-Ec
    assert all(rem[i]**2<=threshold()**2*bp for i in J)
    mbar = M/U
    fmass = mbar/guard.mass(B,y) if y else F(0)
    assert 0<=fmass<=1 and si*si*T<=M*Ec*T0
    Pg = constants.T-mbar
    bound = guard.residual(B,B,y,y,mbar,mbar,Pg)
    assert bound and z<=bound[0] and max(t[i] for i in J)<=bound[1]
    test = guard.box(B,B,y,y,fmass,fmass)
    assert isinstance(test,dict) and test,(d,n,exceptional,spread,test)
    law = sparse(p,edge,m)
    mat = [[cov(i,j) for j in I] for i in I]
    Q,score,dev,cond = {},{},{},{}
    for x in law:
        sol = solve(mat,[x[i]-p[i] for i in I])
        cond[x] = {i:p[i]+sum(cov(i,j)*sol[j] for j in I) for i in J}
        Q[x] = total(cond[x],J)
        score[x] = sum(h[i]*sol[i] for i in I)
        dev[x] = Q[x]+sum(x)-P
        assert dev[x]==beta*A*sum(t[i]*sol[i] for i in I)-H*score[x]
    def mean(fn):
        return sum(px*fn(x) for x,px in law.items())
    W = mean(lambda x:dev[x]**2)
    Vp = V-W
    L = V-y*B
    Dreg = 1-y*B/(b*C)+2*si/(b*T0)+M*L/(b*T*T0)+si**2/(b*U*T0**2)
    assert Vp*Dreg==L
    inc = 2*constants.up(mbar*y*B/(constants.T*Pg))+mbar*V/(constants.T*Pg)
    assert Dreg<=1+inc and W<=(y*B+V*inc)/(1+inc)
    if Vp<F(1,4):
        assert W<=F('1.08')*y*B and E<=constants.e*U*dv
        stats['small']+=1
        if m:
            stats['small_with_peel']+=1
        bottom = {x:max(F(1,5),phi(Q[x])) for x in law}
        vmin = mean(bottom.get)
        assert vmin<=Vp
        vari = {x:F(1,4)-(F(1,4)-bottom[x])*(F(1,4)-Vp)/(F(1,4)-vmin)
                for x in law}
    else:
        vari = dict.fromkeys(law,Vp)
    assert mean(vari.get)==Vp
    P0 = total(p,J)
    G0 = total(h,J)/T0
    D = u-2*G0
    raw = sum(cnt[i]*rows(i,J) for i in J)
    assert raw==mean(lambda x:Q[x]*(Q[x]-1))+Vp
    D1 = raw/T0**2
    target = D1*(1-mean(lambda x:dev[x]*score[x])/H)+Vp/(H*T0**2)
    mx = {x:(Q[x]/T0**2+D1*(1+score[x]))/H for x in law}
    assert target==raw/(H*T0)-mean(lambda x:(Q[x]-1)*mx[x])
    ax = {x:(1+Q[x]/P0)/2 for x in law}
    # Round only the chosen displacement down. Then solve its moment equation
    # exactly; the auxiliary positions themselves have rational coordinates.
    step = max(constants.f0,constants.down(max(0,L/(1+inc)-F(1,4))))
    stretch = test['Lam']*D
    sx = {x:step*mx[x]/(stretch*ax[x]) for x in law}
    assert max(map(abs,sx.values()))<=1
    span = stretch*mean(lambda x:ax[x]*(1-sx[x]**2))
    assert abs(target)<=span
    op = [[int(i==j)*(1-2*t[i]/T0)+cnt[j]*t[j]/T0 for j in J] for i in J]
    Z = dict(zip(J,solve(op,[rem[i] for i in J])))
    ind = low+[m+2]
    goals = [cnt[i]*t[i] for i in low]+[A]
    means = [cnt[i]*p[i] for i in low]+[n-P]
    sums = [F(0)]*len(ind)
    moments = [[F(0)]*len(ind) for _ in ind]
    cross = totalmass = F(0)
    for x,px in law.items():
        stats['states']+=1
        part = defaultdict(F)
        for orient in (-1,1):
            factor = (1+orient*target/span)/2
            for key,w in positions(Q[x],vari[x],sx[x],step,orient).items():
                part[key] += factor*w
        assert sum(part.values())==1
        assert sum(w*(k-Q[x])**2 for (_,k),w in part.items())==vari[x]
        cur = F(0)
        for (sign,k),pk in part.items():
            assert k>170 and 0<=n-k-sum(x)<=A/(4*tau)
            ell = T0*stretch*ax[x]*sign/(step*k)
            cur += pk*k*ell
            cross += px*pk*k*(k-Q[x])*ell
            wj = {i:(ell*Z[i]+(rem[i]-Z[i])/H)/D for i in J}
            def group(i,j):
                return k*(k-1)*D*t[i]*t[j]*(1+wj[i]+wj[j])*cnt[i]*(cnt[j]-int(i==j))/raw
            i,j = J
            ii,ij,jj = group(i,i),group(i,j),group(j,j)
            assert ii+2*ij+jj==k*(k-1)
            stats['layers']+=1
            sub = bounded_integer(max(0,k-cnt[j]),min(cnt[i],k),(ii+ij)/(k-1),ii)
            for l,w in sub.items():
                K = [*x,l,k-l,n-k-sum(x)]
                assert sum(K)==n and min(K)>=0 and w>0 and pk>0
                wt = px*pk*w
                totalmass += wt
                stats['atoms']+=1
                for i in ind:
                    sums[i] += wt*K[i]
                    for j in range(i+1):
                        moments[i][j] += wt*K[i]*K[j]
        assert cur==T0*mx[x]
    assert totalmass==1 and cross==T0*target and sums==means
    for i in ind:
        for j in range(i+1):
            if i in low:
                assert moments[i][j]-int(i==j)*means[i]==cnt[i]*(cnt[j]-int(i==j))*edge(i,j)
            err = moments[i][j]-means[i]*goals[j]-means[j]*goals[i]+goals[i]*goals[j]
            assert err==b*(int(i==j)*goals[i]-goals[i]*goals[j]/n)
            stats['moments']+=1
    stats['profiles']+=1


def audit():
    stats = Counter()
    for s in (37,38,40,47,68,81):
        d,n = (s**3+3*s*s-2)//2,s*s
        b = F(d+1-n,d)
        p = (n+s)//2
        y,z,w = squared_branch(d,n,p)
        assert d>=27000 and y-w*b>0 and (y-w*b)**2==z
        above(d,n,b)
        for exc in ((),(F(1,2),),(F(3,2),F(1,3)),(F(1,2),F(2),F(1,4))):
            for j in (0,1,2):
                one(d,n,b,F(1,s+1),exc,F(j,s),stats)
        print('PASS exact switch',d,n,dict(stats),flush=True)
    for d,n in ((27000,1356),(27000,1450),(27001,1783),(32000,2100)):
        b,p = envelope_upper(d,n)
        # At the first onset p=n is active. Its zero has small anchor mass.
        # Use the nearby competing interior branch for the test profile.
        seed = 696 if (d,n)==(27000,1356) else p
        for offset in (F(-2,5),F(-1,5),F(1,5),F(2,5)):
            for exc in ((),(F(1055,1000),),(F(945,1000),)):
                one(d,n,b,F(seed,d*b+seed)+offset/d,exc,F(1,10**7),stats)
        print('PASS one-sided envelope check',d,n,p,seed,dict(stats),flush=True)
    assert stats['small_with_peel']>0
    print('PASS exact reconstructed moments',dict(stats),flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Do not use -O')
    check_onsets()
    constants.check()
    guard.verify()
    audit()
