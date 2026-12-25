"""Exact checks for ACTIVATION_ZH and EXPLICIT_ONSET_ZH. No numerical solver."""
from fractions import Fraction as F
from itertools import combinations,product
from math import prod,comb
from random import Random
from two_choices import node
from audit_integer import bernstein


def threshold():
    # Multiply the two sides of (2) by the common denominator. Reconstruct
    # the difference after division by R using exact Newton differences.
    def value(r):
        h=(1-44*r)**2
        v=(1-8*r)**2
        u=(1-3*r)**2
        z=(1-r*r/2)**2
        return v*u*z-((48*r+36*r*r)*u+2*r*r*(18*r+64*h))*z-(h+3*r*r/4)*v
    assert value(F(0))==0
    def direct(r):
        h=4*(1-44*r)**2
        w=(48*r+36*r*r+2*r*r*(18*r+16*h)/(1-3*r)**2)/(1-8*r)**2
        c=(h+3*r*r)/(4*(1-3*r)**2*(1-r*r/2)**2)
        return (1-w-c)*(1-8*r)**2*(1-3*r)**2*(1-r*r/2)**2
    # value has degree <=8. Nine samples also check the finite differences.
    seq=[value(F(i))/i for i in range(1,10)]
    poly=[F(0)]*8
    basis=[F(1)]
    for k in range(8):
        for i,v in enumerate(basis):poly[i]+=v*seq[0]
        seq=[b-a for a,b in zip(seq,seq[1:])]
        z=[F(0)]*(k+2)
        for i,v in enumerate(basis):
            z[i]-=v
            z[i+1]+=v/(k+1)
        basis=z
    assert seq==[0]
    for j in range(15):
        t=F(j,14*79)
        assert value(t)==direct(t)==sum(v*t**(k+1) for k,v in enumerate(poly))
    c=bernstein(poly,F(0),F(1,79))
    assert min(c)>0
    # d_ij <= 8 R + 2 R^2 and t times the row bound <=20 R+17 R^2.
    # 1/(m-3) <= e*R and m/(m-3) <= z.
    r=F(1,79)
    z=F(392000,391997)
    e=z/4900
    assert 2+4*e+16*r+4<=7
    assert 8+4*z+4+8*r<=18
    assert 1+8*e+7*r/(1-3*r)**2<=2
    assert 4+8+(4+8*r)*e+4*z<=17
    for n in range(2,400):
        # A=(n+1)/(2 sqrt(n)), (n+1) f_A(1/2)=A.
        a2=F((n+1)**2,4*n)
        assert a2-a2*F((n-1)**2,(n+1)**2)==1
        assert a2<=F(n+3,4)
        k=(n+1)//2
        b2=F(k*(n+1-k),n)
        assert b2>=1 and b2*F(n,(n+1)**2)==F(k,n+1)*(1-F(k,n+1))
    print('PASS explicit onset; power coefficients',tuple(map(str,poly)),
          'min Bernstein',min(c),float(min(c)),flush=True)


def patterns(m,n,cand,yd):
    """Check the W, activity, and raw covariance algebra by full enumeration."""
    k=len(cand)
    t=F(n-2,m-2)
    u=1-t
    R=F(n,m-n)
    z=[1-y for y,D in yd]
    mass={g:sum(z[j]*cand[j].count(g)for j in range(k))for g in range(k,m)}
    W=[]
    for i,(y,D) in enumerate(yd):
        assert D==y*(1-y)+R*R*D*D
        assert D*(1-R*R/2)<=y*(1-y)
        tmp=[]
        for g in cand[i]:
            V=[z[j]*cand[j].count(g)/max(mass[g],4/t)if j!=i else F(0)for j in range(k)]
            V+= [F(0)]*(m-k)
            V[g]=1-sum(V)
            assert min(V)>=0 and sum(V)==1 and not V[i]
            assert all(V[j]<=t*z[j]/2 for j in range(k))
            tmp.append(V)
        W.append(tmp)
    for ell in range(m):
        x=sum(z[j]*v[ell]for j in range(k)for v in W[j])
        assert x<=(2*z[ell]if ell<k else 1/t+2)
    b=[(y,(1-y)/2,(1-y)/2)for y,D in yd]
    a=[min(1,2*(1-max(q)))for q in b]
    C=[F(0)]*k
    E={}
    for i,j in combinations(range(k),2):
        E[i,j]=[F(0)]*7
    for S in combinations(range(m),n):
        active=[i for i in S if i<k]
        L={}
        c={}
        for i in active:
            y,D=yd[i]
            x,h=L[i]=tuple((sum(v[j]for j in S)-t)/u for v in W[i])
            p=(y+D*(x+h)/2,z[i]/2-(z[i]+D)*x/4+(z[i]-D)*h/4,
               z[i]/2-(z[i]+D)*h/4+(z[i]-D)*x/4)
            assert min(p)>=0 and sum(p)==1
            c[i]=min(v/w for v,w in zip(p,b[i])if w)
            assert 0<=c[i]<=1
            assert 1-c[i]<=R+sum(sum(v[j]for j in S)for v in W[i])/u
            C[i]+=c[i]/comb(m-1,n-1)
        for i,j in combinations(active,2):
            terms=[c[i],c[j],c[i]*c[j]]+[x*y for x in L[i]for y in L[j]]
            for q,x in enumerate(terms):E[i,j][q]+=x/comb(m-2,n-2)
    assert min(C)>=1-3*R
    sums=[[F(0)]*k for _ in range(4)]
    for (i,j),v in E.items():
        assert v[2]>=1-8*R
        G=B=D=F(0)
        for x,l in enumerate(W[i]):
            for y,h in enumerate(W[j]):
                dot=sum(x*y for x,y in zip(l,h))
                assert v[3+2*x+y]==l[j]*h[i]+t/u*((m-2)*dot-(1-l[j])*(1-h[i]))/(m-3)
                G+=dot
                D+=l[j]*h[i]
            B+=l[j]+W[j][x][i]
        delta=abs(v[2]-C[i]*C[j])
        assert delta<=(B+F(4,m-2))/u+16*R*R+R*G
        Q=2*sum(x[j]/z[j]+y[i]/z[i]for x,y in zip(W[i],W[j]))
        for arr,w in zip(sums,(B,G,Q,D)):
            arr[i]+=a[j]*w
            arr[j]+=a[i]*w
    for arr,cap in zip(sums,(8,4/t+8,16,4*t)):assert max(arr)<=cap
    return len(E)


def matching():
    # Four nonidentical binary outputs, random proposal sets, and nonconstant
    # gate probabilities. Enumerate the activated subsets. Each edge uses its
    # exact chance of being first among the clocks incident with its endpoints.
    m,n=6,4
    k=4
    base=[(1-p,p)for p in (F(1,200),F(3,7),F(3,4),F(51,52))]
    tau=[[min(1,(1-y)/y)for y in row]for row in base]
    a=[sum(x*y for x,y in zip(s,h))for s,h in zip(base,tau)]
    q=[[v*y/c for v,y in zip(s,h)]for s,h,c in zip(base,tau,a)]
    assert all(sum(s)==1 for s in q)
    w=F(1,3)
    d={(i,j):F(3+i+2*j,200)for i,j in combinations(range(k),2)}
    dist={(i,j):F(0)for i,j in d}
    cc=dist.copy()
    nodes=0
    for S in combinations(range(m),n):
        lo=tuple(i for i in S if i<k)
        c={i:F(7+(i+sum(S))%4,10)for i in lo}
        for i,j in combinations(lo,2):cc[i,j]+=c[i]*c[j]/comb(m-2,n-2)
        for flags in product([0,1],repeat=len(lo)):
            active=[i for i,b in zip(lo,flags)if b]
            z=prod(c[i]*a[i]if b else 1-c[i]*a[i]for i,b in zip(lo,flags))
            edges=list(combinations(active,2))
            for e in edges:
                total=sum(d[f]for f in edges if set(e)&set(f))
                dist[e]+=z*d[e]/total/comb(m-2,n-2)
            nodes+=1
    for (i,j),v in d.items():
        lhs=v+F(n-2,m-2)*sum(a[h]*(d[tuple(sorted((i,h)))]+d[tuple(sorted((j,h)))])
                              for h in range(k)if h not in (i,j))
        p=dist[i,j]
        assert lhs<=w*cc[i,j]**2 and p>=a[i]*a[j]*v/w
        for sign in (-1,1):
            h=sign*v*min(base[i])*min(base[j])
            for x,y in product([0,1],repeat=2):
                G=(-1)**(x+y)*h
                assert abs(G)<=v*base[i][x]*base[j][y]*tau[i][x]*tau[j][y]
                s=q[i][x]*q[j][y]
                joint=s+G/(w*p)
                assert joint>=0 and (joint-s)*w*p==G
    print('PASS activation and matching; activity patterns',nodes,'edges',len(dist),flush=True)


def tests():
    if not __debug__:raise RuntimeError('Run without -O')
    threshold()
    matching()
    rng=Random(9871)
    cnt=0
    for m,n,k in [(9,4,6),(11,4,8),(11,5,7),(12,4,5)]:
        y=[F(j,9)for j in rng.choices(range(1,9),k=k)]
        yd=[node(m,n,t,t)for t in y]
        c=[tuple(rng.choices(range(k,m),k=2))for i in range(k)]
        cnt+=patterns(m,n,c,yd)
    print('PASS weighted candidate identities on proposal subsets; pairs',cnt,flush=True)


if __name__=='__main__':tests()
