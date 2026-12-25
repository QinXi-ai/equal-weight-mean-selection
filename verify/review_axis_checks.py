"""Independent rational checks for axis rotation, mixed bounds and feedback.

No imports from the interval guard. All checks are local formulas only.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt
from random import Random


def root(v):
    s=10**14
    return F(isqrt(v*s*s//1),s)


def sqrt(v):
    return root(v)+F(1,10**14)


def verify_joint(rng,stats):
    for _ in range(48):
        n=5
        beta=F(rng.randrange(7,13),1000)
        blo=beta-F(1,1000)
        bhi=beta+F(1,1000)
        b=F(21,25)
        low=b-F(1,50)
        U=b-F(rng.randrange(3,9),100)
        f=F(rng.randrange(-3,4),100)
        g=F(9,50)
        assert g*f+blo>=0
        vals=[f+(g-f)*F(rng.randrange(11),10) for _ in range(n)]
        t=[F(rng.randrange(1,12),100) for _ in range(n)]
        p=[(1-x)*s for x,s in zip(vals,t)]
        exact_m=sum(t)/U
        m=exact_m+F(1,20)
        wt=sum(p)+F(1,30)
        z=[(x-f)/(g-f) for x in vals]
        upm=sum(v*a for v,a in zip(z,p))+F(1,100)
        lom=sum((1-v)*a for v,a in zip(z,p))+F(1,100)
        c0=sum(x*s for x,s in zip(vals,t))/b
        e0=sum(x*x*s for x,s in zip(vals,t))/b
        c=abs(c0)*b/U+F(1,100)
        e=e0*b/U+F(1,100)
        cn=min(c,max(0,-f)*m)
        a,d=1-bhi*m,1-e
        aa,dd=1-beta*sum(t)/b,1-e0
        det=a*d-bhi*c*c
        real=aa*dd-beta*c0*c0
        assert 0<det<=real and aa*det<=a*real and dd*det<=d*real
        assert -cn<=c0<=c and U<b
        sigma=F(2,15)
        G0=F(rng.randrange(-3,10),100)
        G,gn=F(1,10),F(3,100)
        for h in map(F,('0.3','0.5','0.8','1')):
            assert h*g>=f
            tilt=[h+(1-h)*v for v in z]
            mu=sum(v*a for v,a in zip(tilt,p))
            w=mu+F(1,30)
            at=(1-h)/(g-f)
            sa=h-at*f
            A=[(beta+g*x)/(1-x) for x in vals]
            B=[(g-x)/(1-x) for x in vals]
            for i,x in enumerate(vals):
                for j,y in enumerate(vals):
                    assert A[i]>=0 and B[i]>=0
                    assert (A[i]*A[j]+beta*B[i]*B[j])/(beta+g*g)==(
                            beta+x*y)/((1-x)*(1-y))
                    stats['rotation entries']+=1
            ak=(bhi+g*g)/low**2
            bk=bhi*(g-f)**2/((1-f)**2*(bhi+g*g))
            ma=min(ak*w,b/low*(bhi*m*sa+(bhi*at+g*sa)*c+at*g*e))
            mb=min(bk*w,b*bhi*(g-f)**2*m/((1-f)*(bhi+g*g))*
                   (h if 2*h>=1 else 1/(4*(1-h))))
            D=max(x*y for x,y in zip(p,tilt))
            rho=max(2*D,h*(1-max(p)))
            assert rho==h*(1-max(p))
            for copies in (1,10,25,50):
                probs=[]
                for raw,k,lim,div in ((A,ak,ma,1/(beta+g*g)),(B,bk,mb,beta/(beta+g*g))):
                    ax=max(raw)
                    az=copies*sum(x*y*v for x,y,v in zip(raw,p,tilt))
                    lim*=copies
                    assert ax*ax*div<=k and ax*az*div<=lim
                    pr=max(k,min(k*(w*copies)**2/rho**2,(lim+k*rho**2/(4*lim))/(rho-D)))
                    probs.append(pr)
                    for prob in (pr,pr+F(2,100),pr+F(1,5)):
                        if az*az*div>rho*rho*prob:
                            assert ax*az*div/prob+rho*rho*ax/(4*az)+D<=rho
                            stats['long column']+=1
                        else:
                            stats['short column']+=1
                stats['two probabilities feasible']+=int(sum(probs)<=1)
            for bits in product((0,1),repeat=n):
                v=[x-y for x,y in zip(bits,p)]
                X=sum(v)
                Y=sum(x*y for x,y in zip(vals,v))
                V=abs(sum(x*y for x,y in zip(tilt,v)))
                s0=max((V+(1-h)*upm)/h,min(wt,V+(1-h)*lom))
                s1=max(g*V+(g*h-f)*lom,abs(f)*V/h+(g-f/h)*upm)
                assert abs(X)<=s0 and abs(Y)<=s1
                def bound(r,s):
                    left,right=r+s*f,r+s*g
                    one=abs(right)*V+abs(right*h-left)*lom
                    two=abs(left)*V/h+abs(right-left/h)*upm
                    return min(abs(r)*s0+abs(s)*s1,max(one,two))
                def rect(r,R,s,S):
                    return max(bound(x,y) for x in (r,R) for y in (s,S))/(low*det)
                Q=(dd*X+c0*Y)/(b*real)
                W=(beta*c0*X+aa*Y)/(b*real)
                assert abs(Q)<=rect(0,d,-cn,c)
                assert abs(W)<=rect(-bhi*cn,bhi*c,0,a)
                assert abs(beta*Q+G0*W)<=rect(-bhi*max(gn*c,G*cn),bhi*(d+G*c),
                                               -bhi*cn-gn*a,bhi*c+G*a)
                assert abs(beta*Q-sigma*W)<=rect(-sigma*bhi*c,bhi*(d+sigma*cn),
                                                  -bhi*cn-sigma*a,bhi*c)
                stats['joint states']+=1


def verify_feedback(stats):
    for r,n0,delta,j in product((F(8),F(9)),range(84,128,5),(0,3,7,13),range(7,13)):
        d=r**3
        n=F(n0)
        z=r*r/n
        if not F('.5')<=z<=F('.797'):continue
        eta=F('1.3')/r
        b=1-eta
        beta=b/n
        kap=2*b-1-beta
        bar=F(j,100)
        ts=(bar*(1-F(delta,100)),bar*(1+F(delta,100)))
        g=lambda x:eta-kap*x/(1-2*x)
        T=bar*d
        chi=1-T/n
        if chi<=F(1,25):continue
        H=d*sum(x*g(x) for x in ts)/2
        if H<=0:continue
        C=chi*T
        U=H*H/C
        V=b*C-H*H
        G=H/T
        H0=T*g(bar)
        Ve=b*C-H0*H0
        sigma=H/(n-T)
        B=V-F('.24')
        if Ve<F('.24') or B<=0 or U<=F('.04'):continue
        rho=H*(H0-H)/B
        assert 0<=rho<=F(1,2)
        assert Ve==F('.24')+B*(1-2*rho)-(rho*B/H)**2
        t=T/(r*r)
        a=H*(eta-G)/U
        assert 4*a*(1+a)*z*U<=(r*eta)**2
        for gap in (F(0),F('0.001'),F('0.01')):
            L,R=r-gap,r+gap
            tl,tr=t-gap,t+gap
            cl,cu=C/r**2-gap,C/r**2+gap
            ul,ub=U-gap,U+gap
            p0,p1=chi-gap,chi+gap
            Bh=B+gap
            u=1-beta-gap
            hl=root(cl*L**2*ul)
            assert 0<hl<=H
            assert root(ul*p0/tr)/R<=G<=sqrt(ub*p1/tl)/L
            assert sigma<=(z+gap)*sqrt(ub*tr/p0)/L
            el=u*tl+(1-2*tr/L)*root(ul*p0/tr)
            eh=tr+(1-2*tl/R)*sqrt(ub*p1/tl)*(1+Bh/(2*hl**2))
            assert el<=r*eta<=eh
            assert a<=eh*sqrt(cu/ul)-p0
            bl,bu=1-eh/L,1-el/R
            assert bl<=b<=bu
            assert (2*bl-1-beta-gap)*tl*root(cl/ub)/(1-2*tl/R)+rho*B/(tr*R**2*ub)<=a
            assert (2*bu-1-beta+gap)*tr*sqrt(cu/ul)/(1-2*tr/L)+rho*Bh/(tl*L**2*ul)>=a
            w=max(0,eh-u*tl)/(1-2*tl/L)
            assert w>=r*g(bar)
            assert max(F('.24'),tl*L**2*(bl*p0-tr*w*w))<=Ve<=F('.24')+Bh*(1-2*rho)
            stats['feedback profiles']+=1


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    out=Counter()
    verify_joint(Random(19012),out)
    verify_feedback(out)
    assert min(out.values())>0 and out['long column']
    print('PASS local axis checks',dict(out))
