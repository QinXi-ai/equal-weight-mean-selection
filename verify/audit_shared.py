"""Aggregate original moments and construct integer laws using state sharing.
Also exercise the group range and heterogeneity identities independently.
"""
from fractions import Fraction as F
from random import Random
from itertools import product,combinations
from math import isqrt
from audit_four_layers import bounded_integer
from exceptional import four, solve, phi, dot
from clique_layers import median_split

def sparse(p,w,m):
    # Exact all-pairs distribution when the exceptional mass is small.
    a={}
    for n in (2,1):
        for I in combinations(range(m),n):
            x=tuple(int(i in I) for i in range(m))
            if n==2:
                a[x]=w(*I)
            else:
                i,=I
                a[x]=p[i]-sum(r*y[i] for y,r in a.items())
    a[(0,)*m]=1-sum(a.values())
    assert min(a.values())>0
    return a

def example(s,exc,j):
    n=s*s
    d=(s**3+3*n-2)//2
    b=F(d+1-n,d)
    h=(n+s)//2
    B0=d+1-2*h
    Y0=2*n*h*(d-h)-h*B0-2*d*(h-1)*n*b
    assert d>=200**3 and Y0>0 and Y0**2==h*B0*(4*(d-h)*n*(n-h)+h*B0)
    beta=b/n
    alpha=1+beta
    lam=1/alpha
    m=len(exc)
    u,v=m,m+1
    I=range(m)
    J=[u,v]
    Z=range(m+2)
    N=[1]*m+[(d-m)//2,d-m-(d-m)//2]
    def total(values,A):
        return sum(N[i]*values[i] for i in A)
    t=[x/(s+1) for x in [*exc,1-F(j,s),1+F(j,s)]]
    p=[b*x+(2*b-alpha)*x*x/(1-2*x) for x in t]
    a=[alpha*x-y for x,y in zip(t,p)]
    r=[x/y for x,y in zip(a,p)]
    T=total(t,Z)
    P=total(p,Z)
    A=n-T
    H=T-P
    tau=(1-b+H/A)/(1-beta+2*H/A)
    assert 0<min(t)<=max(t)<=tau<A/4
    def W(i,l):
        return (2*b-alpha)*t[i]*t[l]*(1/(1-2*t[i])+1/(1-2*t[l]))/2
    def cov(i,l):
        return (p[i] if i==l else W(i,l))-p[i]*p[l]
    def row(i,S):
        return sum((N[l]-int(i==l))*W(i,l) for l in S)
    V=sum(N[i]*(p[i]+row(i,Z)) for i in Z)-P**2
    assert V==b*T*(1-T/n)-H*H
    e=[1+row(i,Z)/p[i]-P-V/P for i in Z]
    E0=sum(N[i]*p[i]*e[i]**2 for i in Z)
    E1=sum(N[i]*p[i]*(r[i]-total(a,Z)/P)**2 for i in Z)
    assert E0==E1*((b*(1-T/n)-H)*lam)**2
    assert V>=F(1,4)
    if V==F(1,4):assert not m and j==0 and phi(P)==V
    if V>F(1,4):
        assert E0/(V-F(1,4))+E1<F('.759')
    if m or V<320:
        assert V<320
        # These examples have a predetermined exception set. Tests are
        # deliberately stronger than the threshold decisions in section 6.
        assert all(e[i]**2>F('.06')**2*max(V,F('.04')) for i in I)
    else:assert V>=320
    P0=total(p,J)
    S0=total(a,J)
    ell=(b*(1-T/n)-H)/alpha
    et={i:e[i]-total([p[l]*e[l] for l in Z],J)/P0 for i in J}
    y={i:P0*p[i]-S0*a[i] for i in J}
    Y=total(y,J)
    M=[[cov(i,l) for l in I] for i in I]
    law=sparse(p,W,m)
    D={i:row(i,J) for i in J}
    Tr=total(D,J)
    wt={}
    q={}
    L={}
    Q={}
    dev={}
    for x in law:
        z=solve(M,[x[i]-p[i] for i in I])
        L[x]=sum(a[i]*z[i] for i in I)
        q[x]={i:p[i]+sum(cov(i,l)*z[l] for l in I) for i in J}
        Q[x]=total(q[x],J)
        dev[x]=Q[x]+sum(x)-P
        assert all(0<f<1 for f in q[x].values())
    Wp=sum(law[x]*dev[x]**2 for x in law)
    Vp=V-Wp
    assert Vp>=F(1,4)
    assert Wp<=F('1.155')*sum(p[i]*e[i]**2 for i in I)
    offsets={}
    cc={}
    nu={}
    mx=0
    for x in law:
        px=Q[x]
        T1=px**2-px+Vp
        wt[x]=law[x]*T1/Tr
        offsets[x]=(b-S0)*lam/ell+lam*Tr*L[x]/(ell*px)
        for i in J:
            assert Tr*q[x][i]/px-D[i]==-p[i]*et[i]*offsets[x]
        h1,nu[x]=four(px,Vp)
        _,cc[x]=median_split(nu[x],px,T1)
        mx=max(mx,max(abs(1+z) for z in cc[x].values()))
    assert sum(wt.values())==1
    bar=sum(wt[x]*offsets[x] for x in law)
    assert bar==1+lam/ell*sum(law[x]*(dev[x]+Vp/Q[x])*L[x] for x in law)
    avg=sum(wt[x]*abs(offsets[x]) for x in law)
    limit=max(max(abs(z) for z in offsets.values()),avg+mx*abs(bar))
    ac={x:bar*(limit-abs(offsets[x]))/(limit-avg) for x in law}
    assert sum(wt[x]*ac[x] for x in law)==bar
    if m:assert len(set(ac.values()))>1
    atoms=[]
    branches=0
    for x in law:
        check={i:0 for i in J}
        for k,pr in nu[x].items():
            assert k>100 and 4*(n-k-sum(x))*tau<=A and n>=k+sum(x)
            c=-offsets[x]+(1+cc[x][k])*ac[x]
            assert abs(c)<=limit
            b1={i:p[i]*et[i]*c for i in J}
            assert total(b1,J)==0
            for i in J:check[i]+=pr*k*(D[i]+b1[i])
            A0=[[(1-2*y[i]/Y)*int(i==l)+N[l]*y[l]/Y for l in J] for i in J]
            sol=dict(zip(J,solve(A0,[b1[i]/(lam*y[i]) for i in J])))
            def pair(i,l):
                return (W(i,l)+lam*y[i]*y[l]*(sol[i]+sol[l])/Y)*k*(k-1)/Tr
            aa=N[u]*(N[u]-1)*pair(u,u)
            ab=N[u]*N[v]*pair(u,v)
            bb=N[v]*(N[v]-1)*pair(v,v)
            assert aa+2*ab+bb==k*(k-1)
            nu1=bounded_integer(max(0,k-N[v]),min(N[u],k),(aa+ab)/(k-1),aa)
            for a1,w in nu1.items():
                atoms.append(([*x,a1,k-a1,n-sum(x)-k],law[x]*pr*w))
            branches+=1
        for i in J:assert check[i]==Tr*q[x][i]
    assert sum(w for K,w in atoms)==1
    assert all(sum(K)==n and min(K)>=0 and w>0 for K,w in atoms)
    x=[t[i]*N[i] for i in Z]+[A]
    p0=[p[i]*N[i] for i in Z]+[n-P]
    for i in range(m+3):
        assert sum(K[i]*w for K,w in atoms)==p0[i]
        for l in range(m+3):
            if i in Z and l in Z:
                lhs=sum(w*K[i]*(K[l]-int(l==i)) for K,w in atoms)
                assert lhs==N[i]*(N[l]-int(i==l))*W(i,l)
            lhs=sum(w*(K[i]-x[i])*(K[l]-x[l]) for K,w in atoms)
            assert lhs==b*(int(i==l)*x[i]-x[i]*x[l]/n)
    return (len(law),branches,len(atoms))

def heterogeneity(rng):
    # Exact l -> tau change of parameter, including both endpoints.
    count=0
    for j in range(1,50):
        l=F(j,5000)
        tau=l*(3-2*l)/(1+2*l)
        u=1-F(j,10**6)
        sig=tau*F(j%7,12)
        eta=tau*(u+2*sig)-sig
        kap=u-2*eta
        def g(t):
            return (eta-u*t)/(1-2*t)
        assert 1-2*tau==(1-2*l)**2/(1+2*l)
        assert (g(l)+sig)*(3-2*l)==2*tau*(u+2*sig)
        for i in range(101):
            t=tau*i/100
            gap=l*(g(l)+sig)**2-t*(g(t)+sig)**2
            assert gap==(u+2*sig)**2*(t-l)**2/(1-2*t)**2*(4*l/(1+2*l)**2-t)
            assert t*(g(t)-g(l))**2<=(3-2*l)/(1+2*l)*gap
            count+=1
    for j in range(100):
        b=F(rng.randint(950,995),1000)
        n=rng.randrange(10**3,10**5)
        T=F(rng.randrange(1,10*n),10)
        H=F(rng.randrange(1,1000),2000)
        chi=1-T/n
        C=T*chi
        w=b-H**2/C
        G=H/T
        if G==1:continue
        beta=b/n
        assert ((H-b*chi)**2/C+w*(1+beta)**2)/(b*(1-G)**2)==1+w*(1+(1+beta)*(1-chi))/(T*(1-G)**2)
        count+=1
    print('PASS maximum gap, dispersion and energy identities',count)

def ranges(rng):
    tests=0
    for m,l in [(9,3),(10,3),(12,4),(16,5)]:
        z=[(F(rng.randrange(-50,51),500),F(rng.randrange(-50,51),500)) for _ in range(m)]
        x=sum(max(v[i]**2 for v in z) for i in (0,1))
        E=sum(dot(t,t) for t in z)
        U=[[dot(t,b) for b in z] for t in z]
        h=sum(sum(w)-w[i] for i,w in enumerate(U))/(m*(m-1))
        f=[(sum(w)-w[i]-(m-1)*h)/(m-2) for i,w in enumerate(U)]
        assert sum(v*v for v in f)<=x*E
        C=1/(1-h)
        L=1-F(1,l)
        a=L*m/(m-2)
        beta=L**2*(m-1)/(m-3)
        D=2*x/(1-x)
        for I in list(combinations(range(m),l))[:180]:
            e={i:-C/a*(f[i]-sum(f[j] for j in I)/l) for i in I}
            assert max(abs(v) for v in e.values())<=D
            for i,j in combinations(I,2):
                assert abs(e[i]/(1+e[i])-e[j]/(1+e[j]))<=D/(L*(1-D)**2)
                for t in (0,1):
                    avg=sum(z[q][t] for q in I)/l
                    diff=(z[i][t]-avg)/(1+e[i])-(z[j][t]-avg)/(1+e[j])
                    M=max(v[t]**2 for v in z)
                    assert C/beta*diff**2<=4*M/((1-x)*L**2*(1-D)**4)
                    tests+=1
    print('PASS within-group ranges',tests)

def check():
    if not __debug__:raise RuntimeError('Use normal Python')
    rng=Random(65294)
    heterogeneity(rng)
    ranges(rng)
    a=b=c=t=0
    for s in [252,254,320,500,2000]:
        for exc in [[],[F(1,5)],[F(5,2)],[F(1,4),F(5,2)],[F(1,3),F(5,2),F(1,8)]]:
            for j in (0,1,3):
                v1,v2,v3=example(s,exc,j)
                a+=v1
                b+=v2
                c+=v3
                t+=1
        for j in (10,25,40):
            v1,v2,v3=example(s,[],j)
            a+=v1
            b+=v2
            c+=v3
            t+=1
        print('checked switch s',s,'d',(s**3+3*s*s-2)//2,'n',s*s,flush=True)
    print('PASS original grouped laws with shared corrections',t,'profiles',a,'states',b,'state-layers',c,'atoms')

if __name__=='__main__':check()
