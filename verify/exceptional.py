"""Rational implementation and verification for EXCEPTIONAL_ZH.md.

Small exceptional groups can be given by an explicit probability table.
All identities are checked before applying either analytic clique criterion.
"""
from fractions import Fraction as F
from math import ceil,floor,isqrt
from itertools import product
from clique_layers import median_split
from energy_clique import dot,proof as energy


def phi(x):
    return (x-floor(x))*(floor(x)+1-x)


def four(Q,U):
    """Symmetric random shift, followed by unbiased adjacent rounding."""
    assert type(Q)==type(U)==F and U>=phi(Q)
    def var(h):
        return h*h+(phi(Q+h)+phi(Q-h))/2
    j=isqrt(floor(U))
    # h in [sqrt((U-1/4)_+),sqrt(U)], truncated only at integer bounds.
    H={F(max(0,j-1)),F(j+1),F(j)}
    for u in [Q,-Q]:
        e=u-floor(u)
        for a in range(max(0,j-1),j+2):
            H.add(a+e)
    H=sorted(H)
    points=[(x,var(x)) for x in H]
    for i in range(len(points)-2,-1,-1):
        x,v=points[i]
        y,w=points[i+1]
        if v<=U<w:
            h=x+(y-x)*(U-v)/(w-v)
            break
    else:raise ArithmeticError((Q,U,points))
    assert h>=0 and var(h)==U
    if U>=F(1,5):assert h>=F(1,5)
    nu={}
    for t in [Q-h,Q+h]:
        a=floor(t)
        for k,mass in [(a,1-t+a),(a+1,t-a)]:
            if mass:nu[k]=nu.get(k,F(0))+mass/2
    assert sum(nu.values())==1 and sum(v*k for k,v in nu.items())==Q
    assert sum(v*(k-Q)**2 for k,v in nu.items())==U
    if len(nu)>1 and min(nu)>=2:
        tau,c=median_split(nu,Q,Q*Q-Q+U)
        assert max(abs(t) for t in c.values())*min(nu)*h<=Q*(max(nu)-1)
    return h,nu


def solve(A,y):
    if not y:return []
    n=len(y)
    U=[list(row)+[b]for row,b in zip(A,y)]
    for i in range(n):
        p=U[i][i]
        assert p>0
        U[i]=[a/p for a in U[i]]
        for j in range(n):
            if i!=j:
                U[j]=[a-U[j][i]*b for a,b in zip(U[j],U[i])]
    out=[row[-1] for row in U]
    assert all(dot(x,out)==v for x,v in zip(A,y))
    return out


def small_law(p,W,I):
    assert len(I)<=2
    if not I:return {():F(1)}
    if len(I)==1:
        q=p[I[0]]
        return {(0,):1-q,(1,):q}
    i,j=I
    t=W(i,j)
    m={(1,1):t,(1,0):p[i]-t,(0,1):p[j]-t,(0,0):1+t-p[i]-p[j]}
    assert min(m.values())>=0
    return {x:v for x,v in m.items()if v}


def verify(p,a,lam,n,I=(),given=None,require=True,complete=True):
    if not __debug__:raise RuntimeError('Run without -O')
    assert type(lam)==F and lam>0
    assert len(p)==len(a) and all(type(t)==type(u)==F and 0<t<1 and abs(u)<t for t,u in zip(p,a))
    m=len(p)
    assert len(set(I))==len(I) and set(I)<=set(range(m))
    J=[i for i in range(m) if i not in I]
    def W(i,j):
        return p[i] if i==j else lam*(p[i]*p[j]-a[i]*a[j])
    def cov(i,j):
        return W(i,j)-p[i]*p[j]
    A=[[cov(i,j)for j in I]for i in I]
    def rows(group):
        s=sum(p[i] for i in group)
        t=sum(a[i]for i in group)
        return {i:lam*(p[i]*(s-p[i])-a[i]*(t-a[i]))for i in group}
    P=sum(p)
    d=rows(range(m))
    V=P-P*P+sum(d.values())
    column=[d[i]-p[i]*(P-1)for i in I]
    lost=dot(column,solve(A,column))
    pi=small_law(p,W,I) if given is None else given
    assert sum(pi.values())==1 and min(pi.values())>0
    for t,i in enumerate(I):
        for s,j in enumerate(I):
            assert sum(v*x[t]*x[s]for x,v in pi.items())==W(i,j)
    q={};Q={}
    for x in pi:
        assert len(x)==len(I) and all(b in (0,1)for b in x)
        u=solve(A,[b-p[i]for b,i in zip(x,I)])
        q[x]={i:p[i]+dot([cov(i,j)for j in I],u) for i in J}
        assert all(0<=v<=1 for v in q[x].values())
        Q[x]=sum(q[x].values())
    for i in J:
        assert sum(pi[x]*q[x][i]for x in pi)==p[i]
        for t,j in enumerate(I):
            assert sum(pi[x]*q[x][i]*x[t]for x in pi)==W(i,j)
    assert sum(pi[x]*(sum(x)+Q[x]-P)**2 for x in pi)==lost
    target=V-lost
    if target>=F(1,4):U={x:target for x in pi}
    else:
        base={x:max(F(1,5),phi(Q[x])) for x in pi}
        total=sum(pi[x]*v for x,v in base.items())
        if not total<=target:return None
        mix=(target-total)/(F(1,4)-total)
        U={x:(1-mix)*v+mix/4 for x,v in base.items()}
    assert sum(pi[x]*U[x] for x in pi)==target
    T0={x:Q[x]**2-Q[x]+U[x]for x in pi}
    D=rows(J)
    T=sum(D.values())
    assert T==sum(pi[x]*T0[x]for x in pi)>0
    w={i:sum(pi[x]*T0[x]*q[x][i]/Q[x] for x in pi)/T for i in J}
    P0=sum(p[i]for i in J)
    S0=sum(a[i]for i in J)
    y={i:P0*p[i]-S0*a[i]for i in J}
    z={i:P0*a[i]-S0*p[i]for i in J}
    Y=sum(y.values())
    assert 2*max(y.values())<Y and min(y.values())>0
    count=0;passed=0
    pair={(i,j):F(0) for i in J for j in J if i<j}if complete else {}
    check={i:F(0)for i in J}
    for x in pi:
        h,nu=four(Q[x],U[x])
        if min(nu)<2 or max(nu)+sum(x)>n or len(nu)<2:return None
        _,coeff=median_split(nu,Q[x],T0[x])
        marginal={i:F(0)for i in J}
        for k,b in nu.items():
            tau=pi[x]*b*k*(k-1)/T
            shift={i:T*(q[x][i]/Q[x]-w[i])+coeff[k]*(D[i]-T*w[i])for i in J}
            assert sum(shift.values())==0
            u={i:shift[i]/(lam*y[i])for i in J}
            a0={i:y[i]/(Y-2*y[i]) for i in J}
            t=sum(a0[i]*u[i]for i in J)/(1+sum(a0.values()))
            g={i:(u[i]-t)*Y/(Y-2*y[i])for i in J}
            assert sum(y[i]*g[i]for i in J)==t*Y
            r={i:y[i]*(1+g[i])for i in J}
            t0={i:y[i]*g[i]for i in J}
            if min(r.values())>0:
                radius=max((z[i]/r[i])**2 for i in J)+max((t0[i]/r[i])**2 for i in J)
                M=int(sum(r.values())/max(r.values()))-int(min(r.values())!=max(r.values()))
                ok=(radius<=1 if k==2 else
                    2*M>=3*k+1 and radius<=F(M-k-1,k*M-k-1))
                if not ok and k>2:
                    ok=bool(energy(k,[r[i]for i in J],[(z[i]/r[i],t0[i]/r[i])for i in J]))
            else:ok=False
            if require and not ok:return None
            count+=1
            passed+=int(ok)
            for i in J:
                check[i]+=tau*shift[i]
                marginal[i]+=tau*(D[i]+shift[i])/(k-1)
            if complete:
                degree={i:F(0)for i in J}
                for i,j in pair:
                    v=tau*lam*(r[i]*r[j]-z[i]*z[j]-t0[i]*t0[j])/Y
                    if ok:assert v>=0
                    pair[i,j]+=v
                    degree[i]+=v
                    degree[j]+=v
                assert sum(degree.values())==pi[x]*b*k*(k-1)
                for i in J:assert degree[i]==tau*(D[i]+shift[i])
        assert all(marginal[i]==pi[x]*q[x][i]for i in J)
    assert not any(check.values()) and all(v==W(*ij)for ij,v in pair.items())
    return count,passed


def tests():
    cases=0
    for s in range(-10,11):
        Q=7+F(s,20)
        for U in [phi(Q),F(1,4),F(2,5),F(1),F(7,3),F(11),F(13)]:
            four(Q,U)
            cases+=1
    print('PASS symmetric shift and median bound',cases,flush=True)
    from preceding import check_branch
    from two_cliques import low
    totals=rows=0
    for d,n,h in [(9,4,3),(12,5,4),(26,9,6),(19,12,4)]:
        b,hi=check_branch(d,n,h-1)
        t=F(h)/(d*b+h)
        for s in range(1,4):
            v=[t+(i%3-1)*F(s,50000)for i in range(d)]
            p,a,lam=low(v,n,b)
            for I in [(),(0,),(1,2)]:
                res=verify(p,a,lam,n,I)
                if res:
                    assert res[0]==res[1]
                    totals+=res[0]
                    rows+=1
    assert (rows,totals)==(24,126)
    print('PASS exceptional group conditional moments',rows,'profiles',totals,'branches',flush=True)


if __name__=='__main__':tests()
