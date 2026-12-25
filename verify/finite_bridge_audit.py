"""Independent unscaled checks for the L-1,L sampling construction.

The interval guard itself is in finite_bridge_core.py. Samples here check its
normalization and the latent sampling identities, not the continuous theorem.
"""
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
from csv import reader
from outward import I,UNIT
from finite_bridge_core import terminal,frozen,TOP
from finite_bridge_rows import check,cutoff


def hit(a,b):
    a,b=I(a),I(b)
    assert a.lo<=b.hi and b.lo<=a.hi,(a,b)
    assert max(a.hi-a.lo,b.hi-b.lo)*10**30<UNIT,(a,b)


def shape(h,J,K):
    return ((h*J)**2-h*(h-1)*(J*J-1)/K).sqrt(),h*J-(h-1)*(J-1)/K


def single(h,e,delta):
    L=2*h+e
    l=(L-1,L)
    b=[a-1 for a in l]
    x=I(F(1,L))
    sl=I(L).sqrt()
    j=h-1
    J=I(L)-delta
    R=h*J
    c=1/(J+1)
    rho=[I(F(B,N)) for B,N in zip(b,l)]
    w1=(c-I(F(1,L+1)))/(I(F(1,L))-I(F(1,L+1)))
    prob=[w1,1-w1]
    K=1/sum(w/r for w,r in zip(prob,rho))
    pi=[w*K/r for w,r in zip(prob,rho)]
    p,q=pi
    A,G=shape(h,J,K)
    P=K*h*(1-c)
    V=K*A*c
    T=[I(F(h*(a+1-h),a)).sqrt() for a in l]
    Y=[I(F(h*(a-1),a+1)) for a in l]
    Z=[T[i]*b[i]/(l[i]+1) for i in range(2)]
    r=[y-P for y in Y]
    E=[Y[i]**2-Z[i]**2 for i in range(2)]
    H0=sum(pi[i]*Z[i]**2 for i in range(2))
    N=[(V*Z[i]-r[i]*Z[1-i])/H0 for i in range(2)]
    D=[(l[i]+1-2*h)/(b[i]*T[i]) for i in range(2)]
    d0=(P-j)/V
    s=[(N[1-i]-N[i]*d0)/(N[1-i]-D[i]) for i in range(2)]
    d=Y[1]-Y[0]
    C=-sum(pi[i]*b[i]*r[i]*(1-T[i]*N[1-i]) for i in range(2))
    rec=[]
    assert terminal(e,x,I(delta),rec) is None
    expect=(V/sl,*N,p,q,L*d,delta/p,(1-delta)/q,H0/L,
            C*H0/(p*q*d*L*sl),G/A,*s,E[1]-E[0],K*G/L,
            (P**2-V**2)/(L*L),Y[0]/L,Y[1]/L,
            D[0]*L*sl,D[1]*L*sl,d0*L*sl,P/L,K)
    assert len(expect)==len(rec[0])
    for a,b0 in zip(expect,rec[0]):hit(a,b0)
    hit(sum(pi[i]*N[i]**2 for i in range(2)),1)
    hit(Z[1]*N[0]-Z[0]*N[1],d)
    assert C>0 and N[0]*T[1]>1 and N[0]>N[1]*G/A
    assert s[1]*E[0]>s[0]*E[1] and (1-D[1]**2)*s[1]>(1-D[0]**2)*s[0]
    assert Z[1]>D[1]*s[1]*(P**2-V**2)/(2*j)
    assert (K*G-K*L*TOP)*(Z[0]-D[0]*s[0]*P)>K*A*(d0*Z[0]-D[0]*s[0]*V)
    profiles=[]
    clipped=0
    params=[(F(0),F(1,10)),(F(0),F(2,5)),(F(0),F(69,100))]
    params.extend((t,TOP) for t in (F(0),F(1,5),F(1,2),F(4,5),F(1)))
    params.extend((F(1),a) for a in (F(4,5),F(17,20),F(9,10),F(97,100)))
    for t,y in params:
        Kt=K+t*(rho[1]-K)
        at,gt=shape(h,J,Kt)
        Yt=I(L*y)
        if Yt>gt:continue
        v=(at-(at**2-4*Yt*(gt-Yt)).sqrt())/2
        r0=v/(at*c)
        u=Yt-R*v/at
        O=t*u/L
        W=[Kt*u-O+Y[0]*r0,Kt*u+Y[1]*r0]
        Zt=[a*r0 for a in Z]
        A0=[b[i]*(T[i]*N[1-i]-1)+2*(W[i]-N[1-i]*Zt[i]) for i in range(2)]
        F0=[W[i]*(b[i]-W[i])-Zt[i]*(b[i]*T[i]-Zt[i]) for i in range(2)]
        val=F0[1]/p
        root=2*val/(A0[1]+(A0[1]**2+4*p*(1-N[0]**2)*val).sqrt())
        def values(w):
            m=[(W[i]+r[i]*w/d)/b[i] for i in range(2)]
            z=[(Zt[i]+r[i]*N[1-i]*w/d)/b[i] for i in range(2)]
            return m,z
        m,z=values(root)
        hit(m[1]*(1-m[1])-z[1]*(T[1]-z[1]),0)
        if y>=TOP:
            rec=[]
            assert frozen(e,x,I(delta),I(t),I(y),y==TOP,rec) is None
            W0=Kt*(p*b[0]+q*b[1]-K*G)/(p*q)
            aa=-(j*(J-1)+Kt*u)/(L-1)-b[0]+2*W[0]+t*u/L
            F1=m[0]*(1-m[0])-z[0]*(T[0]-z[0])
            expect=(gt/L,r0,u/L,F0[1]*L/(p*b[1]**2),root*sl,
                    (A0[1]-A0[0])/sl,W0*L,aa/L,F1,z[0]*sl,z[1]*sl,*N)
            assert len(expect)==len(rec[0])
            for a,b0 in zip(expect,rec[0]):hit(a,b0)
            hit(b[0]**2*F1,u*(q*W0+t*aa/L)-q*(A0[1]-A0[0])*root)
        if z[0]<0:
            assert t==1 and y>TOP
            m,z=values(Zt[0]/(q*N[1]))
            hit(z[0],0)
            clipped+=1
        for i in (0,1):
            assert m[i]>0 and m[i]<1 and z[i].hi>=0 and 2*z[i]<T[i]
            assert (m[i]*(1-m[i])-z[i]*(T[i]-z[i])).hi>=0
        if 0<t<1:
            f=(T[0]-(T[0]**2-4*m[0]*(1-m[0])).sqrt())/2
            assert K*u/(2*(L-2))<F(7,20)*z[0]/f
        hit(sum(prob[i]*l[i]*m[i] for i in (0,1))+prob[0]*O,Yt)
        if t>0:assert O>0 and O<1
        profiles.append((t,Kt,Yt,u,v/at,m,z,O))
    count=0
    for (a,Ka,Ya,ua,sa,ma,za,oa),(b0,Kb,Yb,ub,sb,mb,zb,ob) in product(profiles,repeat=2):
        if a<b0:continue
        # Direct average over the L(L-1) ordered distinct positions.
        bridge=min(a,b0)-a*b0
        ca=K*ua/(2*(L-1)*(L-2))
        cb=K*ub/(2*(L-1)*(L-2))
        pair=sum(prob[i]*l[i]*(l[i]-1)*(ma[i]*mb[i]-za[i]*zb[i])
                 for i in (0,1))
        pair+=prob[0]*l[0]*(oa*mb[0]+ob*ma[0]-bridge*(ca*ub+cb*ua)/L)
        Ab,_=shape(h,J,Kb)
        target=(Ka*Ya-(Ka-Kb)*R*sa)*Yb-Kb*Ab**2*sa*sb
        hit(pair,target)
        count+=1
    return len(profiles),count,clipped


def ghost():
    # An explicit rational two-type fixed-total law with one hidden group.
    # Group means p and 1-p, both of size n.  The two groups share negative
    # off-diagonal covariance -f^2=-p(1-p)/(2n-1).
    cand=atoms=0
    for n,p,q in product((6,9,13),(F(4,5),F(5,6)),(F(15,16),F(49,50))):
        s=n*p
        v=n*n*p*(1-p)/(2*n-1)
        f2=p*(1-p)/(2*n-1)
        j=s//1
        gap=s-j
        a=(v-gap*(1-gap))/(s*(n-s)-gap*(1-gap))
        assert 0<=a<=1
        for t in (F(1,7),F(1,2),F(7,8)):
            target=t/2
            r=t*(1-t)/(9*n)
            # Regress on the master labels, then forget the hidden group and
            # independently refresh at the retained positions.
            direct=r/(2*n*f2*q)
            g=direct
            S0=S1=S2=S3=S4=F(0)
            for J,b in ((0,a*(1-p)),(n,a*p),(j,(1-a)*(1-gap)),(j+1,(1-a)*gap)):
                c=F(J,n)
                c2=F(J*(J-1),n*(n-1))
                mean=q*c+(1-q)*p
                prod=q*q*c2+2*q*(1-q)*c*p+(1-q)**2*p*p
                omitted=target-direct*(J-s)+g*(n-J-(n-s))
                assert 0<=omitted<=1
                S0+=b
                S1+=b*mean
                S2+=b*prod
                S3+=b*omitted
                S4+=b*mean*omitted
                atoms+=1
            assert S0==1 and S1==p and S2==p*p-q*q*f2
            assert S3==target and S4==p*target-r
            cand+=1
    print('PASS rational hidden-label regressions',cand,'count atoms',atoms)


def cell_samples():
    # Recompute the original branch and water level at both ends and the
    # harmonic midpoint of a deterministic sample of the interval file.
    count=0
    with Path('finite_bridge_cells.csv').open(encoding='ascii') as stream:
        rows=reader(stream)
        next(rows)
        for i,(d,h,L,l,u,case) in enumerate(rows):
            if i>100 and i%47:continue
            d,h,L,l=map(int,(d,h,L,l))
            u=int(u) if u else None
            a,b=F(0) if u is None else F(1,u),F(1,l)
            for z in sorted({a,b,(a+b)/2}):
                D=d-2*h+1
                q=h*D*(4*(d-h)*(1-h*z)+h*D*z*z)
                B=(h*(2*(d-h)-D*z)-I(q).sqrt())/(2*d*(h-1))
                X=d*B
                K0=(d-1)/(d*(1+B*z))
                t=h/(X+h)
                p=B*t+(2*B-1-B*z)*t*t/(1-2*t)
                J=1/(1-d*p/h)-1
                A,G=shape(h,J,K0)
                hit(A,X)
                hit(G,d*(1+B*z-B))
                assert (J-(L-1)).hi>=0 and (L-J).hi>=0
                hit((J*(d-h)+h-1)*h/(d-h+(h-1)*J),X)
                theta=(1-B)/(1-B*z)
                w=theta/(1+((1-2*theta)*(1-d*z*theta)).sqrt())
                T=2*w*(1-w)
                sigma=((1-B*z)*T-(1-B))/(1-2*T)
                hit(sigma,d*z*(1-B*z+2*sigma)*w*w)
                hit(T,(1-B+sigma)/(1-B*z+2*sigma))
                if z:
                    k=1/(1-K0)
                    assert k<=1/z
                    P=d*(B*T+(2*B-1-B*z)*T*T/(1-2*T))
                    at=(P-d*(1+B*z)*T)/X
                    if at>0:
                        ell=(P+h*J*at)/k
                        m=ell-h*J*at/L
                        AL,GL=shape(h,J,I(F(L-1,L)))
                        g=GL/L
                        assert (1-m)*(m+g-1)>=(AL/L)**2*at
                        assert ell<1 and G/k>1-g
                count+=1
    print('PASS original branch and water samples',count)


def main():
    if not __debug__:raise RuntimeError('Do not use -O')
    n=points=pairs=clips=0
    for h,e,delta in product((4,5,7,10,16,24,36,50),(-1,0),
                             (F(1,100),F(1,5),F(1,2),F(4,5),F(99,100))):
        p,m,c=single(h,e,delta)
        n+=1
        points+=p
        pairs+=m
        clips+=c
    print('PASS unscaled terminal cases',n,'marginals',points,
          'ordered-position pairs',pairs,'clipped',clips)
    ghost()
    cell_samples()


if __name__=='__main__':main()
