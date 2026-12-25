"""Exact regressions for REVIEW_RIGIDITY_ZH.md. Run with python -B."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb
from review_kkt_check import Poly


def identities():
    d,n,p,b,s,v,r=map(Poly,'dnpbsvr')
    k=p-1
    D=d-2*p+1
    h,z=d*b+p,d*b-p
    P=n*k*z**2-d*p*D*((2*n-1)*b-n)
    H=(2*n-1)*b-n
    def g(x):return (n+b)*x**2-n*b*x
    assert (g(s)*(1-2*s)+(g(s).derivative('s')*(1-2*s)+2*g(s))*(v-s))*(1-2*v)-g(v)*(1-2*s)**2==H*(v-s)**2
    reduced=d*((n+b)*D-2*n*b*(d-1))*s**2+2*n*k*h*s-n*k*p
    assert (g(d*s)-n*k*p)*(1-2*s)+(2*d*s-2*p+1)*d*g(s)==reduced
    assert p*reduced+n*k*(h*s-p)**2==P*s**2
    assert k**2*(D+2)*z**2-p*(p-2)*D*(z+1)**2==(D+2*k**2)*z**2-p*(p-2)*D*(2*z+1)
    assert (d-1)*z-(p-2)*(2*p*D-(2*p-1)*z+z)==(D+2*k**2)*z-2*p*(p-2)*D
    assert p*h*D-p*(p*D+(d-p)*z)==p*(p*D-k*z)
    assert p*(p*D+(d-p)*z)-k*h*D==(D+p*k)*z-p*(p-2)*D
    assert d*p*D*(n*b*h-(n+b)*p)-n*z*p*(p*D+(d-p)*z)==-p*P
    assert (d-2)*(d-3)-2*(p-2)*(d-3)+(p-2)*(p-3)==(d-p)*(d-p-1)
    for q in [k,k-1]:
        # Difference after adding an external point to q distinct tails.
        assert (q-k)*(q-p)*r+v*(1+r+2*q*r-(1+(2*p-1)*r))==2*(q-k)*r*(v-1)
    print('PASS 11 polynomial identities')


def check(d,n,p,b,perturb):
    I=range(d)
    k=p-1
    h=d*b+p
    root=p/h
    z=d*b-p
    D=d-2*p+1
    rho=z/(2*p*D-(2*p-1)*z)
    assert (2-F(1,n))*b-1==k*z*z/(p*d*D)
    assert (d-1)*rho>(1+rho)*(p-2)
    t=[root+perturb*F(i-d//2+1,100000) for i in I]
    a=sum(t)
    s=a/d
    L=2*a-2*p+1
    assert L>0 and 0<min(t)<=max(t)<F(1,2) and a<n
    diag=[L/(1-2*x) for x in t]
    V=a*(1-a/n)+sum(Di*x*(1-x/n) for Di,x in zip(diag,t))
    N=a*a-k*p+sum(Di*x*x for Di,x in zip(diag,t))
    B=N/V
    assert b*V-N==k*(h*s-p)**2/(p*(1-2*s))+L*(2*b-1-b/n)*sum((x-s)**2/(1-2*x) for x in t)/(1-2*s)**2
    assert (B==b)==(perturb==0)
    m=[x*(B-(1+B/n)*x)/(1-2*x) for x in t]
    U={(i,j):t[i]*m[j]+t[j]*m[i]-(1+B/n)*t[i]*t[j] for i,j in combinations(I,2)}
    assert 2*sum(U.values())-2*k*sum(m)+k*p==0
    w={k:p-sum(m),p:sum(m)-k}
    if not perturb:
        assert sum(m)==p*(p*D+(d-p)*z)/(h*D)
        assert all(x==1/rho for x in diag)
    mp=[sum(v for A,v in U.items() if i in A)-(k-1)*m[i] for i in I]
    mq={p:mp,k:[m[i]-mp[i] for i in I]}
    shift={q:[x-q*w[q]/d for x in mq[q]] for q in (k,p)}
    assert all(sum(row)==0 for row in shift.values())
    R={(i,j):v-sum(q*(q-1)*w[q]/(d*(d-1))+(shift[q][i]+shift[q][j])*(q-1)/(d-2) for q in (k,p)) for (i,j),v in U.items()}
    assert not any(sum(v for A,v in R.items() if i in A) for i in I)
    cp=F(d*(d-1)*(d-2)*(d-3),p*(p-1)*(d-p)*(d-p-1))
    atoms={}
    omega={}
    for q in (k,p):
        c=F(d*(d-1),q*(d-q))
        omega[q]=w[q]-c*q*max(map(abs,shift[q]))-(q==p)*cp*comb(p,2)*max(map(abs,R.values()))
        assert omega[q]>0
        if d>10:continue
        for A in combinations(I,q):
            mass=w[q]+c*sum(shift[q][i] for i in A)+(q==p)*cp*sum(R[e] for e in combinations(A,2))
            assert mass>=omega[q]
            atoms[A]=mass/comb(d,q)
    if d>10:return 0,0
    assert sum(atoms.values())==1
    for i,j in product(I,repeat=2):
        assert sum(v*((i in A)-t[i])*((j in A)-t[j]) for A,v in atoms.items())==B*t[i]*((i==j)-t[j]/n)
    tau=min(omega[k]*k*(d-k)*(d-k-1),omega[p]*p*(p-1)*(d-p))/(d*(d-1)*(d-2))
    err=[]
    G=[[int(i==j)*diag[i]+1+F((i+1)*(j+1),10**6) for j in I] for i in I]
    VG=sum(G[i][j]*t[i]*((i==j)-t[j]/n) for i,j in product(I,repeat=2))
    for labels in combinations_with_replacement(range(d+1),n):
        u=[labels.count(i) for i in I]
        q=sum(u)
        value=sum(diag[i]*(u[i]-t[i])**2 for i in I)+(q-a)**2
        assert value-N==sum(diag[i]*u[i]*(u[i]-1) for i in I)+(q-k)*(q-p)
        err.append(value+sum((i+1)*(u[i]-t[i]) for i in I)**2/10**6)
    alpha=sum(G[i][i] for i in I)/(sum(diag)+d)
    C=max([2]+[(1+4*sum(abs(F(k,d-1)-t[j]) for j in I if j!=i))/(1-2*t[i]) for i in I])
    assert max(abs(G[i][j]-alpha*(int(i==j)*diag[i]+1)) for i,j in product(I,repeat=2))<=C*(VG*B-min(err))/tau*(1+d*(max(diag)+1)/(sum(diag)+d))
    return len(atoms),len(err)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    identities()
    cases=[(4,2,2,F(3,4)),(6,3,2,F(2,3)),(6,3,3,F(2,3)),
           (9,4,3,F(2,3)),(9,4,4,F(2,3)),(40,14,7,F(7,10)),(40,14,8,F(7,10))]
    rows=[check(*case,e) for case in cases for e in (0,1)]
    print('PASS',len(rows),'moment profiles,',sum(a for a,_ in rows),'atoms,',sum(b for _,b in rows),'legal counts')
    print('For d=40 only moment and positivity formulas were evaluated, without subset enumeration.')
