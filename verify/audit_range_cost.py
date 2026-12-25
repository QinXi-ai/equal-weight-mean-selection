"""Independent finite checks for the common-centre peeling proof.

Two exchangeable residual types allow the whole mixture to be rebuilt without
the clique theorem.  The zero/one/two-point law is used only for test outliers.
The schedule and the activation inequalities are checked separately.
"""
from fractions import Fraction as F
from itertools import combinations, product
from collections import Counter, defaultdict
from math import isqrt
from random import Random
from exceptional import solve, phi
from audit_shared import sparse
from audit_four_layers import bounded_integer
from audit_shifted import above, adjacent, sqlo, squared_branch
from audit_residual import envelope_upper
import guard_range_cost as default_guard


def setup(R,end,c=F('.13')):
    default_guard.parameters(R,c,F(1,4),end)


def onset(d,n,p):
    assert 2<=p<n and d>n+p
    assert (n-1)*p*(n-p)>(d-n-p)**2
    assert (n-1)**3<=(2*d-3*(n-1))**2 and 2*d>=3*(n-1)
    print('PASS onset threshold',d,n,p)


def schedules():
    rng=Random(20261224)
    count=slots=pairs=0
    for l in range(1,23):
        for rep in range(6):
            # Synthetic scaled scores. Include opposite signs, ties and zeros.
            b=F(23,25)
            beta=F(rep+1,4200)
            g=F(2,25)
            a=[g*F(rng.randrange(-8,9),8) for _ in range(l)]
            u=[(beta+g*abs(x))/(b*b) for x in a]
            times=defaultdict(F)
            nodes=sorted(range(l),key=u.__getitem__,reverse=True)
            used=F(0)
            for k in range(1,l+1):
                width=u[nodes[k-1]]-(u[nodes[k]] if k<l else 0)
                if not width:continue
                # Slot r of K_k consists of pairs with sum r modulo k.
                for r in range(k):
                    chosen=set()
                    for i in range(k):
                        j=(r-i)%k
                        if i>=j:continue
                        assert i not in chosen and j not in chosen
                        chosen.update((i,j))
                        times[tuple(sorted((nodes[i],nodes[j])))] += width
                    used+=width
                    slots+=1
            assert used==sum(u)<=1
            for i,j in combinations(range(l),2):
                q=(beta+a[i]*a[j])/((1-a[i])*(1-a[j]))
                assert times[i,j]==min(u[i],u[j])>=abs(q)
                if q:
                    w=(a[i]-a[j] if q>0 else a[i]+a[j])
                    assert w*w<=min(2*g*g,2*g*(abs(a[i])+abs(a[j])))
                pairs+=1
            count+=1
    print('PASS integrated schedules',count,'matching slots',slots,'pairs',pairs)


def rounded(q,V,h,s,sign):
    # Interpolate adjacent rounding with and without the reduced extra variance.
    extra=max(0,V-h*h*(1-s*s))
    eps=F(1,1<<32)
    radius=sqlo(extra)+eps
    tab=[]
    for v in [F(0),radius]:
        out=defaultdict(F)
        for j,z in product((-1,1),repeat=2):
            at=q+sign*h*(j-s)+v*z
            for k,w in adjacent(at):out[j,k]+=w*(1+j*s)/4
        assert sum(out.values())==1 and min(out.values())>=0
        assert sum(k*w for (j,k),w in out.items())==q
        assert sum(k*j*w for (j,k),w in out.items())==q*s+sign*h*(1-s*s)
        var=sum((k-q)**2*w for (j,k),w in out.items())
        tab.append((var,out))
    (lo,x),(hi,y)=tab
    assert lo<=V<=hi,(lo,V,hi,s,q,h)
    z=(V-lo)/(hi-lo) if hi>lo else 0
    return {k:v for k in set(x)|set(y) if (v:=(1-z)*x[k]+z*y[k])}


def audit_one(R,end,d,n,b,t0,factors,spread,stats,*,guard=default_guard):
    if guard is default_guard:setup(R,end)
    m=len(factors)
    L=m+2
    rows=range(L)
    I=range(m)
    J=(m,m+1)
    cnt=[1]*m+[(d-m)//2,(d-m+1)//2]
    t=[t0*f for f in (*factors,1-spread,1+spread)]
    beta=b/n
    kap=2*b-1-beta
    g=[(1-b-(1-beta)*x)/(1-2*x) for x in t]
    p=[q*(1-v) for q,v in zip(t,g)]
    def total(x,ids=rows):return sum(cnt[i]*x[i] for i in ids)
    T=total(t)
    P=total(p)
    H=T-P
    A=n-T
    U=H**2/(T*A/n)
    s=H/A
    tau=(1-b+s)/(1-beta+2*s)
    assert 0<min(t)<=max(t)<=tau<A and R**3<=d<=end**3
    def edge(i,j):
        return kap*t[i]*t[j]*(1/(1-2*t[i])+1/(1-2*t[j]))/2
    def cov(i,j):
        return (p[i] if i==j else edge(i,j))-p[i]*p[j]
    V=P-P**2+sum(cnt[i]*(cnt[j]-int(i==j))*edge(i,j) for i in rows for j in rows)
    assert V==b*T*A/n-H*H and phi(P)<=V<=guard.Vmax
    B=V-F(1,4)+guard.defect
    H0=T*(1-b-(1-beta)*T/d)/(1-2*T/d)
    D=H0**2-H**2
    a=H*(1-b-H/T)/U
    q=H*(H0-H)/T
    Y=[H*(H/T-v) for v in g]
    assert 0<=2*T*q<=D<=B and B>0
    assert sum(cnt[i]*t[i]*(Y[i]+q)**2/(a*U+Y[i]) for i in rows)==T*q
    # Check the tangent identity, its optimized consequence and the raw
    # projection inequality separately. Use no floating-point arithmetic.
    delta=max(0,a-F(1,2)+T/d-V/(2*U*T))
    assert delta**2*U*T<=(1-2*T/d)*(V-2*T*q)
    chi=A/n
    for step in (F(1,137),F(1,5),F(4,7),F(23,24)):
        y=T*(1-step)/d
        gy=(1-b-(1-beta)*y)/(1-2*y)
        h=H*gy/U
        assert h==chi+q/U+(a-q/U)*step/(1-2*y)
        assert h*h<=(chi+V/(U*T))*(chi+step/(1-step))
        assert (d*y*gy)**2<=b*d*y*(1-d*y/n)
        stats['tangents']+=1
    M=sum(t[i] for i in I)
    T0=T-M
    si=sum(t[i]*Y[i] for i in I)
    Ec=sum(t[i]*Y[i]**2 for i in I)+si**2/T0
    rem=[q0+si/T0 for q0 in Y]
    y=Ec/(U*B)
    z=sum(cnt[i]*t[i]*rem[i]**2 for i in J)/(U*B)
    assert (y+z)*U*B==sum(cnt[i]*t[i]*Y[i]**2 for i in rows)
    bp=max(B,guard.f0**2)
    cut2=guard.cut**2*(1-guard.fall*y)**2*bp
    assert all(rem[i]**2>=cut2 for i in I),(d,n,factors,spread,'outlier')
    assert all(rem[i]**2<=cut2 for i in J),(d,n,factors,spread,'residual')
    assert M<=U*guard.mass(B,y)
    mbar=M/U
    x=mbar/guard.mass(B,y) if y else F(0)
    pg=guard.T-guard.Utop*mbar
    rc=guard.bound_cost(B,B,y,y,mbar,mbar,pg)
    assert rc and z<=rc[0] and max(t[i] for i in J)<=rc[1]
    if hasattr(guard,'Scap'):
        assert max(t)<=guard.Tmax and H/T<=guard.newG
        assert guard.newT<=T and guard.Gfloor<=min(g)
        assert all(beta+g[i]*g[j]>=0 for i in rows for j in rows)
        assert all(a+yi/U<=(1+a)*guard.Scap for yi in Y)
        mn=sum(t[i] for i in I if Y[i]<0)/U
        assert z<=max(h-r*mn for h,r in guard.wings)
    assert sum(t[i] for i in I if Y[i]<0)<=U*rc[3]
    assert all(abs(g[i])<=rc[4] for i in I if Y[i]>=0)
    if len(rc)>5:
        assert all(guard.Gmin<=g[i]<=guard.g for i in I if Y[i]<0)
        assert all(g[i]<=rc[5] for i in I if Y[i]>=0)
    check=guard.box(B,B,y,y,x,x)
    assert isinstance(check,dict) and check,(d,n,factors,spread,check)
    mat=[[cov(i,j) for j in I]for i in I]
    law=sparse(p,edge,m)
    states={}
    for omega in law:
        v=solve(mat,[omega[i]-p[i] for i in I])
        score=sum(t[i]*g[i]*v[i] for i in I)
        means=[p[i]+sum(cov(i,j)*v[j] for j in I) for i in rows]
        assert all(0<=means[i]<=1 for i in J)
        P1=total(means,J)
        R1=sum(omega)+P1-P
        assert R1==beta*A*sum(t[i]*v[i] for i in I)-H*score
        states[omega]=(P1,R1,score,means)
    def mean(f):return sum(w*f(k) for k,w in law.items())
    W=mean(lambda x:states[x][1]**2)
    Vp=V-W
    d0=1-y*B/(b*T*A/n)+2*si/(b*T0)+M*(V-y*B)/(b*T*T0)+si**2/(b*U*T0**2)
    db=2*guard.sqrt(mbar*y*B/(guard.T*pg))+mbar*V/(guard.T*pg)
    assert d0*Vp==V-y*B and d0<=1+db
    if Vp<F(1,4):
        stats['small']+=1
        if m:stats['small with outliers']+=1
        low={o:max(F('.215'),phi(states[o][0])) for o in law}
        avg=mean(low.get)
        assert avg<=Vp
        vari={o:F(1,4)-(F(1,4)-low[o])*(F(1,4)-Vp)/(F(1,4)-avg) for o in law}
    else:vari=dict.fromkeys(law,Vp)
    assert mean(vari.get)==Vp
    # Reconstruct the complete measure on integer count vectors.
    P0=total(p,J)
    G0=1-P0/T0
    D0=1-beta-2*G0
    scale=sum(cnt[i]*(cnt[j]-int(i==j))*edge(i,j) for i in J for j in J)
    coef=scale/T0**2
    target=coef*(1-mean(lambda o:states[o][1]*states[o][2])/H)+Vp/(H*T0**2)
    tilt=getattr(guard,'TILT',F(1,2))
    ax={o:1+(tilt if states[o][0]<=P0 else F(1,2))*(states[o][0]/P0-1) for o in law}
    assert 0<min(ax.values())<=mean(ax.get)<=1
    assert (2*P0*(1-mean(ax.get)))**2<=(tilt-F(1,2))**2*mean(lambda o:(states[o][0]-P0)**2)
    mx={o:(states[o][0]/T0**2+coef*(1+states[o][2]))/H for o in law}
    op=[[int(i==j)*(1-2*t[i]/T0)+cnt[j]*t[j]/T0 for j in J]for i in J]
    Z=dict(zip(J,solve(op,[rem[i] for i in J])))
    f=max(guard.f0,guard.root(max(0,(V-y*B)/(1+db)-F(1,4))))
    lam=check['Lam']*D0
    sx={o:f*mx[o]/(lam*ax[o]) for o in law}
    top=lam*mean(lambda o:ax[o]*(1-sx[o]**2))
    assert max(map(abs,sx.values()))<=1 and abs(target)<=top
    goal=[cnt[i]*t[i] for i in rows]+[A]
    expected=[cnt[i]*p[i] for i in rows]+[n-P]
    full=range(L+1)
    first=[F(0)]*(L+1)
    second=defaultdict(F)
    mass=F(0)
    for o,pr in law.items():
        stats['states']+=1
        at=defaultdict(F)
        for direction in (-1,1):
            r=(1+direction*target/top)/2
            for key,prob in rounded(states[o][0],vari[o],f,sx[o],direction).items():
                at[key]+=r*prob
        for (sign,k),wt in at.items():
            if not wt:continue
            assert k>=2 and 0<=n-k-sum(o)<=2*A/(3*tau)
            ell=sign*T0*lam*ax[o]/(f*k)
            w={i:(ell*Z[i]+(rem[i]-Z[i])/H)/D0 for i in J}
            def pair(i,j):
                return k*(k-1)*D0*t[i]*t[j]*(1+w[i]+w[j])*cnt[i]*(cnt[j]-int(i==j))/scale
            i,j=J
            ii,ij,jj=pair(i,i),pair(i,j),pair(j,j)
            assert ii+2*ij+jj==k*(k-1)
            stats['layers']+=1
            sub=bounded_integer(max(0,k-cnt[j]),min(cnt[i],k),(ii+ij)/(k-1),ii)
            for l,pw in sub.items():
                K=(*o,l,k-l,n-k-sum(o))
                r=pr*wt*pw
                assert r>0 and sum(K)==n and min(K)>=0
                stats['atoms']+=1
                mass+=r
                for i in full:
                    first[i]+=r*K[i]
                    for j in range(i+1):second[i,j]+=r*K[i]*K[j]
    assert mass==1 and first==expected
    for i in full:
        for j in range(i+1):
            if i<L:
                assert second[i,j]-int(i==j)*first[i]==cnt[i]*(cnt[j]-int(i==j))*edge(i,j)
            err=second[i,j]-first[i]*goal[j]-first[j]*goal[i]+goal[i]*goal[j]
            assert err==b*(int(i==j)*goal[i]-goal[i]*goal[j]/n)
            stats['entries']+=1
    stats['profiles']+=1


def profiles():
    stats=Counter()
    for R,end,s in ((20,25,25),(20,25,27),(20,25,29),(25,30,31),(25,30,33),(25,30,35)):
        d,n=(s**3+3*s*s-2)//2,s*s
        b=F(d+1-n,d)
        p=(n+s)//2
        y,z,w=squared_branch(d,n,p)
        assert y-w*b>0 and (y-w*b)**2==z
        above(d,n,b)
        for vals in ((),(F(1,2),),(F(3,2),F(1,3)),(F(1,2),F(2),F(1,4))):
            for j in (0,1,2):
                audit_one(R,end,d,n,b,F(1,s+1),vals,F(j,s),stats)
        print('PASS exact switch',d,n,dict(stats),flush=True)
    for R,end,d,n,p0 in ((20,25,8000,588,306),(20,25,8000,620,0),
                         (20,25,8453,943,0),(25,30,15625,966,0)):
        b,p=envelope_upper(d,n)
        seed=p0 or p
        for offset in (F(-2,5),F(-1,5),F(1,5),F(2,5)):
            for vals in ((),(F(11,10),),(F(9,10),),(F(107,100),),(F(93,100),)):
                audit_one(R,end,d,n,b,F(seed,d*b+seed)+offset/d,vals,F(1,10**7),stats)
        print('PASS upper envelope coefficients',d,n,p,seed,dict(stats),flush=True)
    # Stress the narrow intersection between the two strict regimes.
    d,n=8000,588
    b,p=envelope_upper(d,n)
    for i in (-40,-32,-29,-26):
        audit_one(20,25,d,n,b,F(306,d*b+306)+F(i,100*d),(F(1059,1000),),F(1,10**7),stats)
    assert stats['small with outliers']>=4
    print('PASS full range-cost mixtures',dict(stats),flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    onset(8000,588,306)
    schedules()
    profiles()
    default_guard.main()
