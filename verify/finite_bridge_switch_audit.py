"""Independent algebra checks for the switch proof (ordinary Python, no solver).

All scalar and conditional identities in the first stage use exact fractions.
Later splits involve square roots, so their full matrix checks use Decimal.
These checks do not replace the interval certificate or the analytic proof.
"""
from csv import DictReader
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import isqrt
from random import Random


def decimal(x):
    return D(x.numerator)/x.denominator


def shape(h,m,J):
    # Start from the unscaled transition parameter, not the guard's a,g.
    K=F(m-1,m)
    A2=(h*J)**2-h*(h-1)*(J*J-1)/K
    G=h*J-(h-1)*(J-1)/K
    return A2/(m*m),G/m


def check_discriminants(h,m,J):
    a,g=shape(h,m,J)
    assert a>1 and 0<g<1
    for j in range(m):
        B2=4*m*m*a*((m-1)*g-j)**2
        A=m*(m-1)*a-j*(j+1)
        C=m*(m-1)*g*g-2*m*j*g+j*(j+1)
        direct=B2-4*A*C
        z=j+1
        Q=z*z+(h-1-2*m*g)*z+m*m*a/h
        assert direct==4*j*(z-h)*Q
        assert A>0 and C>=0
        if j<(m-1)*g:assert direct<=0
    assert (m-1)*(g*F(h*J,m*(J+1))-a/(J+1))*m == \
        (h-1)*(2*h*J/(J+1)-h)
    return m


def solve_difference(Diag,change):
    # Unnormalized change in the diagonal, free of the guard's chi notation.
    T=sum(Diag)
    q=[d/T for d in Diag]
    b=[1-2*p for p in q]
    delta=sum(x/y for x,y in zip(change,b))/(1+sum(p*p/y for p,y in zip(q,b)))
    result=[d+(x-p*p*delta)/y for d,x,p,y in zip(Diag,change,q,b)]
    return result


def entry(diag,i,j):
    return (diag[i] if i==j else 0)-diag[i]*diag[j]/sum(diag)


def projected(diag,q,i,j):
    return ((diag[i] if i==j else 0)-diag[i]*q[j]-diag[j]*q[i]
            +q[i]*q[j]*sum(diag))


def rank_check(diag,p,w,z,depth,stats):
    eps=D('1e-68')
    T=sum(diag)
    m=len(p)
    q=[d/T for d in diag]
    assert min(p)>0 and max(p)<1 and min(diag)>0
    assert abs(sum(p)-round(sum(p)))<eps and abs(sum(w))<eps and abs(sum(z))<eps
    W=sum(x*x/d for x,d in zip(w,diag))
    assert W<1
    v=[x/d/(1-W).sqrt() for x,d in zip(w,diag)]
    vz=sum(x*y for x,y in zip(v,z))
    tmp=[x/d+v_i*vz for x,d,v_i in zip(z,diag,v)]
    norm=(1+sum(x*y for x,y in zip(tmp,z))).sqrt()
    u=[x/norm for x in tmp]
    # Matrix inverse on the zero-sum subspace.  V applied to the candidate
    # inverse must return the original vector, not merely a congruent form.
    for j in range(1,min(m,4)):
        y=[(D(int(i==j)-int(i==0))/diag[i]+v[i]*(v[j]-v[0])
            -u[i]*(u[j]-u[0])) for i in range(m)]
        dy=sum(x*t for x,t in zip(diag,y))/T
        wy=sum(x*t for x,t in zip(w,y))
        zy=sum(x*t for x,t in zip(z,y))
        for i in range(m):
            assert abs(diag[i]*(y[i]-dy)-w[i]*wy+z[i]*zy
                       -int(i==j)+int(i==0))<eps
            stats['inverse']+=1
    for i in range(m):
        assert abs(entry(diag,i,i)-w[i]**2+z[i]**2-p[i]*(1-p[i]))<eps
    if not depth:return
    kids=[]
    for sign in (-1,1):
        x=[v_i+sign*z_i for v_i,z_i in zip(p,z)]
        change=[sign*(1-2*v_i)*z_i for v_i,z_i in zip(p,z)]
        dd=solve_difference(diag,change)
        tt=sum(dd)
        zz=[tt.sqrt()*(d/tt-q_i) for d,q_i in zip(dd,q)]
        kids.append((x,dd,zz))
        rank_check(dd,x,w,zz,depth-1,stats)
    for i in range(m):
        for j in range(i,m):
            ave=sum(x[i]*x[j]+entry(dd,i,j)+zz[i]*zz[j] for x,dd,zz in kids)/2
            target=p[i]*p[j]+entry(diag,i,j)+z[i]*z[j]
            assert abs(ave-target)<eps
            stats['split']+=1


def conditional(h,m,J,seed,stats,depth):
    a,g=shape(h,m,J)
    # Rational x=Bv/y at contact, with small, unequal rational perturbations.
    centre=m*a/(h*J)
    rng=Random(seed)
    points=[centre+F(i,12*m) for i in (-1,0,1)]
    xs=[rng.choice(points) for _ in range(m)]
    y=[(g-x)/(1-x*x/a) for x in xs]
    v=[p*x for p,x in zip(y,xs)]  # v here stores B*v_original
    diag=[p*(1-p)+t*t/a for p,t in zip(y,v)]
    assert all(d==t+(1-g)*p for d,t,p in zip(diag,v,y))
    P=sum(y)
    S=sum(v)
    T=sum(diag)
    V=T-S*S/a
    k=round(P)
    s=1 if P>=k else -1
    f=abs(P-k)
    assert f*(1-f)<=V<F(1,2)
    R=sum(t*t/(d*a) for t,d in zip(v,diag))
    u=max(t/d for t,d in zip(v,diag))
    if R>F(1,2) and 4*R*(1-R)<u*u/a:stats['interior']+=1
    weights=[(V+f*f-f)/2,1-V-f*f,(V+f*f+f)/2]
    offset=[s*i for i in (-1,0,1)]
    zeta=[-s,-s*f*(1-f)/weights[1],s*(1-f*f/weights[2])]
    assert max(map(abs,zeta))<=1
    assert sum(t*p for t,p in zip(weights,zeta))==0
    assert sum(t*p*i for t,p,i in zip(weights,zeta,offset))==V
    nu=sum(t*p*p for t,p in zip(weights,zeta))
    assert nu-V==f*f*weights[0]*(1+weights[0]/weights[2]+4*weights[0]/weights[1])
    q=[d/T for d in diag]
    coeff=[(d-S*t/a)/V for d,t in zip(diag,v)]
    # Store w'_i w'_j = strength * direction_i * direction_j.
    direction=[t-S*r for t,r in zip(v,q)]
    strength=T/(V*a)*(1+(nu-V)*S*S/(a*V*T))
    means=[]
    states=[]
    for n,r in zip(offset,zeta):
        p=[p0+q0*(k+n-P)+r*(c-q0) for p0,q0,c in zip(y,q,coeff)]
        assert 0<min(p)<=max(p)<1 and sum(p)==k+n
        delta=k+n-P
        assert (r==0 and delta==0) or (r!=0 and F(1,2)<=delta/r<=F(3,2))
        # Derive the actual diagonal change directly from the variance.
        dif=[p[i]*(1-p[i])-entry(diag,i,i)+strength*direction[i]**2
             for i in range(m)]
        dd=solve_difference(diag,dif)
        assert min(dd)>0
        # Check the coordinate formula independently against direct
        # variance subtraction. In particular retain E(delta*zeta).
        A=[(c-t)/d for c,t,d in zip(coeff,q,diag)]
        chi=[d1/d0-1 for d0,d1 in zip(diag,dd)]
        bar=sum(t*c for t,c in zip(q,chi))
        rhs=[]
        for i in range(m):
            b=delta/T+r*A[i]
            moment=V*(1/T+A[i])**2+(nu-V)*A[i]**2
            assert moment==sum(prob*((k+j-P)/T+z*A[i])**2
                               for prob,j,z in zip(weights,offset,zeta))
            value=(1-2*y[i])*b+diag[i]*(moment-b*b)
            assert value*diag[i]==dif[i]
            assert value==(1-2*q[i])*chi[i]+q[i]*bar
            rhs.append(value)
            stats['coordinate']+=1
        assert (1-2*max(q))**2*sum(d*c*c for d,c in zip(diag,chi)) <= \
               sum(d*x*x for d,x in zip(diag,rhs))
        means.append(p)
        states.append(dd)
        for i in range(m):
            assert projected(dd,q,i,i)-strength*direction[i]**2==p[i]*(1-p[i])
        if depth is not None:
            dd0=list(map(decimal,dd))
            tt=sum(dd0)
            zz=[tt.sqrt()*(d/tt-decimal(q0)) for d,q0 in zip(dd0,q)]
            ww=[decimal(strength).sqrt()*decimal(x) for x in direction]
            rank_check(dd0,list(map(decimal,p)),ww,zz,depth,stats)
    for i in range(m):
        assert sum(t*p[i] for t,p in zip(weights,means))==y[i]
        assert sum(t*d[i] for t,d in zip(weights,states))==diag[i]
    for i in range(min(m,8)):
        for j in range(i,min(m,15)):
            val=sum(t*(p[i]*p[j]+projected(dd,q,i,j)) for t,p,dd in
                    zip(weights,means,states))-strength*direction[i]*direction[j]
            assert val==y[i]*y[j]-v[i]*v[j]/a+(diag[i] if i==j else 0)
            stats['raw']+=1
    stats['law']+=1


def run(path):
    from collections import Counter
    stats=Counter()
    with open(path,encoding='ascii') as f:rows=list(DictReader(f))
    take=sorted(set(list(range(10))+[j*len(rows)//48 for j in range(48)]+[len(rows)-1]))
    with localcontext() as ctx:
        ctx.prec=90
        for idx in take:
            r=rows[idx]
            h,m=int(r['h']),int(r['m'])
            l,u=(F(r['J_low']),F(r['J_high'])) if 'J_low' in r else \
                (F(r['left']),F(r['right']))
            for x in (l,(l+u)/2,u):
                stats['discriminants']+=check_discriminants(h,m,x)
            if m<=50:
                depth=3 if idx<5 else None
                conditional(h,m,(l+u)/2,idx+2312,stats,depth)
    assert stats['interior']>0 and stats['split']>0
    print('PASS exact equal-marginal discriminants',stats['discriminants'])
    print('PASS rational conditional laws',stats['law'],'in hard region',
          stats['interior'],'weighted raw moment entries',stats['raw'])
    print('PASS exact signed coordinate and regression entries',stats['coordinate'])
    print('PASS decimal split entries',stats['split'],'inverse actions',
          stats['inverse'],'absolute tolerance 1e-68')


if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Do not use -O')
    run(sys.argv[1] if len(sys.argv)>1 else 'finite_bridge_switch_cores.csv')
