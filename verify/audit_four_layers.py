"""Exercise FOUR_LAYERS_ZH on exact square-budget switch points and perturbations.
Use aggregated groups with two regular types. Resolve each k-layer by an explicit
one-dimensional integer law and check the original raw moments after integration.
"""
from fractions import Fraction as F
from math import floor
from itertools import product
from exceptional import solve,small_law,four,phi
from clique_layers import median_split

def regular(s):
    assert s%2==0
    n=s*s
    d=(s**3+3*s*s-2)//2
    b=F(d+1-n,d)
    h=(s*s+s)//2
    D=d+1-2*h
    # Squared branch equation and the sign of the square root.
    R=2*n*h*(d-h)-h*D-2*d*(h-1)*n*b
    assert R>0 and R**2==h*D*(4*(d-h)*n*(n-h)+h*D)
    assert d>=2000**3
    return d,n,b

def bounded_integer(lo,hi,m,f):
    """Construct an integer law with mean m and second falling moment f."""
    l=floor(m)
    assert lo<=m<=hi
    var=f+m-m*m
    top=(hi-m)*(m-lo)
    assert phi(m)<=var<=top
    if m in (lo,hi):
        assert var==0
        return {int(m):F(1)}
    q=F(0) if top==phi(m) else (var-phi(m))/(top-phi(m))
    ans={}
    for k,c in [(lo,q*(hi-m)/(hi-lo)),(hi,q*(m-lo)/(hi-lo)),
                (l,(1-q)*(l+1-m)),(l+1,(1-q)*(m-l))]:
        if c: ans[k]=ans.get(k,F(0))+c
    assert min(ans.values())>0 and sum(ans.values())==1
    assert sum(k*v for k,v in ans.items())==m
    assert sum(k*(k-1)*v for k,v in ans.items())==f
    return ans

def audit(s,exc,spread=F(0),mode='contact'):
    d,n,b=regular(s)
    beta=b/n
    theta=F(n,d+1)
    a0=F(1,s+1)
    I=list(range(len(exc)))
    J=[len(exc),len(exc)+1]
    indices=I+J
    count=[1]*len(I)+[(d-len(I))//2,d-len(I)-(d-len(I))//2]
    if mode=='contact':
        t=[a0*v for v in exc]+[a0*(1-spread),a0*(1+spread)]
    else:
        A=mode
        assert not exc
        t=[(n-A)/d-w*spread/d for w in (1,-F(count[-2],count[-1]))]
    def total(v,S):
        return sum(count[i]*v[i] for i in S)
    p=[b*x+(2*b-1-beta)*x*x/(1-2*x) for x in t]
    T=total(t,indices)
    P=total(p,indices)
    A=n-T
    sigma=(T-P)/A
    tau=(1-b+sigma)/(1-beta+2*sigma)
    assert sigma>=0 and min(t)>0 and max(t)<=tau<A
    def W(i,j):
        return (2*b-1-beta)*t[i]*t[j]*(1/(1-2*t[i])+1/(1-2*t[j]))/2
    def cov(i,j):
        return (p[i] if i==j else W(i,j))-p[i]*p[j]
    def row(i,S):
        return sum((count[j]-(i==j))*W(i,j) for j in S)
    V=P+sum(count[i]*row(i,indices) for i in indices)-P*P
    assert V==b*T*(1-T/n)-(T-P)**2
    assert V+(n-P)*(n-P-1)==(1-beta+2*sigma)*A*(A-tau)
    if mode=='contact' and not exc and not spread:
        assert V==F(1,4) and phi(P)==F(1,4)
    a=[(1+beta)*t[i]-p[i] for i in indices]
    rho=[a[i]/p[i] for i in indices]
    e=[row(i,indices)/p[i]+1-P-V/P for i in indices]
    slope=(b*(1-T/n)-(T-P))/(1+beta)
    assert all(e[i]==slope*(rho[i]-total(a,indices)/P) for i in indices)
    if mode=='contact':
        assert V*1000<6*T*(1-T/n)
        # Threshold order, using rational guards with the conservative B cut.
        # Here all chosen exceptional coordinates exceed the initial threshold
        # and all others satisfy even the smallest possible threshold.
        assert all(e[i]**2>F('.028')**2*max(F('.04'),V) for i in I)
        assert all(e[i]**2<=F('.028')**2*F('.04') for i in J)
    else:
        assert A==mode and A<n/100 and len(I)==0
    matrix=[[cov(i,j) for j in I] for i in I]
    law=small_law(p,W,I)
    C=[]
    for x,pr in law.items():
        z=solve(matrix,[x[i]-p[i] for i in I])
        q={i:p[i]+sum(cov(i,j)*z[j] for j in I) for i in J}
        px=total(q,J)
        rx=sum(x)+px-P
        C.append((x,pr,q,px,rx))
    Vp=V-sum(pr*R*R for X,pr,q,px,R in C)
    Traw=sum(count[i]*row(i,J) for i in J)
    assert Traw==sum(pr*(U*U-U+Vp) for X,pr,q,U,R in C)
    assert mode!='contact' or Vp>=F(1,4)
    Tw={i:sum(pr*(U*U-U+Vp)*q[i]/U for X,pr,q,U,R in C) for i in J}
    D={i:row(i,J)-Tw[i] for i in J}
    P0=total(p,J)
    S0=total(a,J)
    Y=P0**2-S0**2
    y={i:P0*p[i]-S0*a[i] for i in J}
    lam=1/(1+beta)
    atoms=branches=0
    full=[]
    for X,pr,q,U,R in C:
        if mode!='contact' and A<=1:
            G=(1-beta+2*sigma)*A*(A-tau)
            sm=(1+sigma)*A
            nu={n:1-sm+G/2,n-1:sm-G,n-2:G/2}
            assert min(nu.values())>=0 and n-U==sm
        else:
            h,nu=four(U,Vp)
        _,c=median_split(nu,U,U*U-U+Vp)
        for k,r in nu.items():
            assert k+sum(X)<=n and k>100
            rhs={i:(Traw*q[i]/U-Tw[i]+c[k]*D[i])/(lam*y[i]) for i in J}
            assert max(abs(v) for v in rhs.values())<F('.0332')
            mat=[[(1-2*y[i]/Y)*(i==j)+count[j]*y[j]/Y for j in J] for i in J]
            v=dict(zip(J,solve(mat,[rhs[i] for i in J])))
            def M(i,j):
                return (W(i,j)+lam*y[i]*y[j]*(v[i]+v[j])/Y)*k*(k-1)/Traw
            i,j=J
            m=count[i]*((count[i]-1)*M(i,i)+count[j]*M(i,j))/(k-1)
            f=count[i]*(count[i]-1)*M(i,i)
            part=bounded_integer(max(0,k-count[j]),min(k,count[i]),m,f)
            assert sum(p1*a1*(k-a1) for a1,p1 in part.items())==count[i]*count[j]*M(i,j)
            assert sum(p1*(k-a1)*(k-a1-1) for a1,p1 in part.items())==count[j]*(count[j]-1)*M(j,j)
            for a1,p1 in part.items():
                full.append((list(X)+[a1,k-a1,n-sum(X)-k],pr*r*p1))
                atoms+=1
            branches+=1
    assert all(sum(K)==n and min(K)>=0 and r>=0 for K,r in full)
    assert sum(r for K,r in full)==1
    x=[t[i]*count[i] for i in indices]+[A]
    mean=[p[i]*count[i] for i in indices]+[n-P]
    assert all(sum(r*K[i] for K,r in full)==mean[i] for i in range(len(x)))
    for i,j in product(range(len(x)),repeat=2):
        error=sum(r*(K[i]-x[i])*(K[j]-x[j]) for K,r in full)
        assert error==b*(x[i]*(i==j)-x[i]*x[j]/n)
    # Conditional uniform sampling within each regular type recovers
    # every same-group and cross-group pair by the factorial moment checks.
    for i,j in product(indices,repeat=2):
        actual=sum(r*K[i]*(K[j]-(i==j)) for K,r in full)
        assert actual==count[i]*(count[j]-(i==j))*W(i,j)
    return branches,atoms

def main():
    if not __debug__:raise RuntimeError('Use normal Python')
    profiles=branches=atoms=0
    for s in (2530,3000,10000):
        print('switch d,n',*regular(s)[:2])
        for exc in ([],[F(1,4)],[F(5,2)],[F(1,4),F(5,2)]):
            for spread in (F(0),F(1,5*s),F(1,s)):
                t,w=audit(s,exc,spread)
                profiles+=1
                branches+=t
                atoms+=w
        for A in (F(6,s),F(1,5),F(1,2),F(1),F(9,4),F(341,2),F(s*s,101)):
            t,w=audit(s,[],A/8,A)
            profiles+=1
            branches+=t
            atoms+=w
    print('PASS explicit grouped integer laws, profiles',profiles,'state-layers',branches,'atoms',atoms)
if __name__=='__main__':main()
