"""Independent unscaled checks for FROZEN_ZH.md. Standard library only."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from random import Random

from outward import I,UNIT
from guard_faces import check
from two_sizes import branch


def hit(x,y):
    x,y=I(x),I(y)
    assert max(x.lo,y.lo)<=min(x.hi,y.hi),(x,y)
    assert max(x.hi-x.lo,y.hi-y.lo)<UNIT>>76,(x,y)


def data(h,J,K):
    A2=h*h*J**2-h*(h-1)*(J**2-1)/K
    G=h*J-(h-1)*(J-1)/K
    return A2,G


def faces():
    cnt=pair=0
    for L in [100,101,109,180,383,4000,50003]:
        e=-(L%2)
        h=(L-e)//2
        x=F(1,L)
        for du,ds in product(range(0,11,2),repeat=2):
            u=F(du,10)
            s=F(ds,10)
            delta=u+3*x*u+s
            if delta>1:continue
            w=u/2
            v=1-w
            J=L-delta
            f=1+(F(3,2)-u)/L
            K=w*F(L-3,L-2)+v*F(L-1,L)-16*w*v*f**2/L**3
            A2,G=data(h,J,K)
            B=I(A2).sqrt()/L
            g=G/L
            hit(B**2,A2/L**2)
            weights=[w,v]
            ell=[L-2,L]
            R1=F(29,10)-u-delta/2
            r1=1+x*R1
            r2=I((K-w*F(L-3,L-2)*r1**2)/(v*F(L-1,L))).sqrt()
            r=[I(r1),r2]
            t=[-4*v*f*r[1]*I(F(L-1,L)/(K*F(L-3,L-2))).sqrt(),
                4*w*f*r[0]*I(F(L-3,L-2)/(K*F(L-1,L))).sqrt()]
            records=[]
            for y in (F(1,202),F(1,5),F(2,7),F(1,2),F(4,5),F(899,1000),F(9,10)):
                log=[]
                assert check(e,*map(I,[x,u,s,y]),audit=log) is None
                a=(B-(B*B-4*y*(g-y)).sqrt())/2
                val=[]
                for i,l in enumerate(ell):
                    m=y*L/l
                    q=(r[i]*a+t[i]*y/(I(L).sqrt()*L))*L/l
                    T=(m*(1-m)+q**2)/q
                    diff=T*T-F((l+1)**2,4*l)
                    for s1,s2 in zip(log[i],(K,B/I(L).sqrt(),g,r[i],t[i],m,q,diff)):hit(s1,s2)
                    val.append((m,q))
                    cnt+=1
                hit(sum(weights[i]*ell[i]*val[i][0]/L for i in range(2)),y)
                records.append((y,a,val))
            for (y,a,c),(Y,A,C) in product(records,repeat=2):
                orig=K*L/(L-1)*(y*Y-a*A)
                extra=sum(weights[i]*l*(l-1)/(L*(L-1))*(c[i][0]*C[i][0]-c[i][1]*C[i][1])
                          for i,l in enumerate(ell))
                hit(orig,extra)
                pair+=1
    print('PASS unscaled core coefficients',cnt,'pair checks',pair)


def bridge(f,g):return min(f,g)-f*g


def delete(r,f,z,g):
    return (g+(z-f)*bridge(f,g)/(f*(1-f)))/(2*r+g)


def slots():
    rng=Random(300)
    edges=atoms=0
    # Includes small artificial instances. Test the actual conditional two-point laws.
    for r in (2,3,6,18,40):
        for f in (F(1,11),F(1,2),F(10,11)):
            marks=[F(rng.randrange(17),16)for _ in range(r)]
            singles=[g/(2*r+g)for g in marks]
            rates=[[delete(r,f,z,g)for g in marks]for z in range(2)]
            acc=Counter()
            for z,prob in enumerate([1-f,f]):
                targets=rates[z]
                assert min(targets)>=0 and sum(targets)<=F(1,2)
                law={}
                one=targets[:]
                for i in range(r):
                    for j in range(i):
                        avg=sum(a*rates[u][i]*rates[u][j]for u,a in enumerate([1-f,f]))
                        beta=targets[i]*targets[j]*singles[i]*singles[j]/avg if avg else F(0)
                        assert 0<=beta<=targets[i]*targets[j]
                        one[i]-=beta
                        one[j]-=beta
                        law[i,j]=beta
                for i,a in enumerate(one):law[i,]=a
                law[()]=1-sum(law.values())
                assert min(law.values())>=0
                for hitset,b in law.items():
                    for i in hitset:
                        acc[i]+=prob*b
                        acc['z',i]+=prob*b*z
                    if len(hitset)==2:acc[hitset]+=prob*b
                    atoms+=1
            for i,g in enumerate(marks):
                assert acc[i]==singles[i]
                assert (acc['z',i]-f*acc[i])*(1+g/(2*r))==bridge(f,g)/(2*r)
                for j in range(i):
                    assert acc[i,j]==singles[i]*singles[j]
                    edges+=1
    print('PASS frozen deletion atoms',atoms,'earlier pairs',edges)


def permutation():
    cnt=0
    for h in (4,8,54):
        d=2*h+7
        for delta in (F(0),F(2,5),F(3,2),F(2)):
            J=2*h-delta
            L=max(2*h-1,-(-J//1))
            candidates=[]
            for k in sorted({F(L),F(d),L+F(1,20),L+F(3,5),L+F(5,6),F(L+1),L+F(5,4),L+F(7,4)}):
                assert type(k)==F
                A,G=data(h,J,1-1/k)
                r=int(k);f=k-r
                u=G/k
                assert 0<=u<=1 and u*(1+f/(2*r))<=1
                m=[u]*r+([u*f] if k<d else [])
                m+= [F(0)]*(d-len(m))
                assert sum(m)==G
                candidates.append((k,f,r,u,m,G/d))
            for (k,f,r,u,m,p),(l,g,s,v,hp,q) in product(candidates,repeat=2):
                if k<l:continue
                overlap=sum(a*b for a,b in zip(m,hp))
                corr=2*r*u*v*bridge(f,g)/(2*r) if r==s else 0
                result=(sum(m)*sum(hp)-overlap-corr)/(d*(d-1))
                assert result==d*(1-1/k)/(d-1)*p*q,(k,l,f,g,result,d*(1-1/k)/(d-1)*p*q)
                cnt+=1
    print('PASS permutation mixed pairs',cnt)


def regress():
    rng=Random(190)
    cnt=0
    for d in (4,8,17,30):
        n=32*d*d
        b=1-F(1,2*d)
        eta=1-b
        beta=b/n
        t0=(eta+beta)/(1+beta)
        for j in (1,2,d-1):
            t=[t0*F(rng.randrange(1,20),19)for _ in range(j)]
            tar=t0+F(1,100*n)
            g=lambda s:(eta-(1-beta)*s)/(1-2*s)
            m=lambda s:(1-g(s))*s
            H=[g(s)*s for s in t]
            R=n-sum(t)
            z=sum(H)/R
            ft=(sum(s*g(s)**2 for s in t)+sum(H)**2/R)/b
            co=[-tar*(1/R+(g(tar)+z)*(g(s)+z)/(b*(1-ft)))for s in t]
            V=[[int(i==k)*b*s-beta*s*u-H[i]*H[k] for k,u in enumerate(t)] for i,s in enumerate(t)]
            assert sum(map(abs,co))<=min(m(tar),1-m(tar))
            for k,s in enumerate(t):
                assert sum(row[k]*c for row,c in zip(V,co))+m(tar)*m(s)==(2*b-1-beta)*tar*s*(1/(1-2*s)+1/(1-2*tar))/2
                cnt+=1
    print('PASS regression recovered original products',cnt)


def band(d,h,N):
    assert N>=2*d
    Q=I.span(0,F(1,N))
    B,c,t=branch(d,h,Q)
    b=B/d
    k=d*(1+b*Q)/(1+B*Q)
    J=1/c-1
    assert 2*h<=d and h>=51 and b<1 and 2*b>1+b*Q
    assert J>=2*h-2 and J<=2*h and k>=2*h
    beta=b*Q
    theta=(1-b)/(1-beta)
    loss=(1-beta)*((1-(1-2*theta).sqrt())/2)**2
    sigma=d*loss*Q/(1-d*Q/2)
    assert sigma<1-b and d*(beta+sigma**2)/2<b
    test=d*Q/(1-d*Q/2)+2*d*d*sigma*(1-b+sigma)/b
    assert test<b and test<1-sigma
    print('PASS full geometry d',d,'h',h,'all n>=',N,'J',J,'b',b,'regression ratio upper',test.hi/UNIT)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use normal Python')
    faces()
    slots()
    permutation()
    regress()
    for d,h in [(900,53),(1000,57),(5000,174)]:
        band(d,h,32*d*d)
