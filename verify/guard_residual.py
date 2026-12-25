"""Adaptive rational proof for the residual energy bound.

The three coordinates of the box are B, y and the fraction of the allowed
exceptional mass.  All acceptance decisions are rational.  The finite
bisection in residual() only finds a sufficient upper bound.
"""
from collections import Counter
from fractions import Fraction as F
from guard_local_mass import (up,down,upper,lower,T,C,b,g,beta,kap,H,Vmax,U,
                              defect,e,f0,cut,fall,pair,tau,check as check_scalars)
from guard_two_contrasts import coef, CASES


def peak(B):
    # In the failed one-direction test, V+d < Vmax*(1+sqrt(d/(U*T)))^2.
    a = Vmax/(U*T)
    V = B+F(1,4)-defect
    v = (a+up(a*a+(1-a)*(Vmax-V)/(U*T)))/(1-a)
    return upper(v*v*U*T)


def residual(B0,B1,y0,y1,M0,M1,P):
    shift = up(M1*y1*B1/(T*P))
    lo = max(0,cut*(1-fall*y1)*down(max(B0,f0*f0))-shift)
    hi = upper(cut*(1-fall*y0)*up(max(B1,f0*f0))+shift)
    lim = peak(B0)
    assert U>hi
    A0 = F(1,2)
    A1 = F(3,2)
    def bound(z):
        # Necessary if the remaining energy divided by U*B is at least z.
        k = 3-4*(y0+z)
        d = min(lim,F(3,4)+max(k*B0,k*B1))
        if d<0:
            return -1,A0
        a = upper(A0+A1*up(d/(U*T)))
        c0 = lower(max(0,lo-B1/(2*T))**2/((a+lo)*(1+lo)))
        # M0 and M1 bound the actual peeled mass divided by actual U.
        cost = c0*max(0,U**2*M0/B1-y1)
        cap = ((a+1)/2-y0-cost)*(a+hi/U)/(a+1)
        return upper(cap),a
    z,A = bound(F(0))
    if z<0:
        return None
    z = min(e-y0,z)
    # At each iteration the actual value lies in [0,z]. The test only
    # needs a conditional upper bound, not continuity of the optimizer.
    l = F(0)
    for _ in range(9):
        m = (l+z)/2
        f,_ = bound(m)
        if f<m:
            z = m
        else:
            l = m
            z = min(z,f)
    low_d = F(3,4)-3*defect+min((3-4*(y1+z))*B0,(3-4*(y1+z))*B1)
    if low_d>lim:
        return None
    max_t = min(tau,upper((A+hi)/(kap*H+2*(A+hi))))
    return upper(z),max_t


def mass(B,y):
    return y/(cut**2*(1-fall*y))*min(1,B/(f0*f0))


def box(B0,B1,y0,y1,x0,x1):
    # x = actual peeled mass / (actual U * mass(B,y)).
    M = upper(x1*mass(B1,y1))
    m0 = lower(x0*mass(B0,y0))
    P = T-M
    if P<320:
        return 'P'
    remaining = residual(B0,B1,y0,y1,m0,M,P)
    if remaining is None:
        return {}
    z,t = remaining
    # Variance left after regression. Pick h no larger than sqrt(V'-.25),
    # unless using the small-span rounding lemma at h=f0.
    V = min(Vmax,B1+F(1,4))
    d = upper(2*up(M*y1*B1/(T*P))+M*V/(T*P))
    dmin = lower(2*down(m0*y0*B0/(T*(T-m0)))+
                 m0*(B0+F(1,4)-defect)/(T*(T-m0)))
    ratio = B1/(f0*f0)
    if B0*(1-y1)>defect+d/4:
        ratio = min(ratio,(1+d)/(1-y1-(defect+d/4)/B0))
    ratio = upper(ratio)
    h = up(max(f0*f0,(B1*(1-y0)-dmin/4)/(1+dmin)))
    rr = up(min(V,(y1*B1+V*d)/(1+d)))
    # Activation and the two score sums.
    m = (1+g)*M
    d0 = up(12*m)+12
    d1 = up(F(15,2)*m)+9+m
    L = upper(2*m+d0)
    act = upper(pair*L/b**2)
    if act>=1:
        return 'act'
    s0,s1 = d0/2+F(5,3)*up(2*L),d1/2+F(5,3)*up(L)
    xi = pair*M/b
    if xi>=1:
        return 'inverse'
    extra = upper(max(s0,s1)*xi/(1-xi))
    Q,W = upper((s0+extra)/b),upper(g*(s1+extra)/b)
    G = up(1/T)+up(M*y1*B1/(T*P))/H
    G = upper(min(g,G))
    eps = upper(beta*Q+G*W)
    epsA = upper(beta*Q+g*W)
    D = 1-beta-2*G
    sd = 1+2*h+up(V)
    if epsA+sd/C>=1 or 4*tau*(1+g+epsA+sd/C)>=1:
        return 'anchor'
    p = 1-G
    la = lower(p-eps-sd/P)
    high = upper(1+G+eps+sd/P)
    qmin = lower(1-eps/(2*p))
    if la*P<=2 or qmin<=0:
        return 'k'
    # Use the original qmin expression as an upper bound in K1.
    K1 = upper((1-eps/(2*p))/la)
    K2 = upper((1+eps**2/(4*p*(p-eps)))/p*(p-eps)/la)
    v = upper(g*up(M/(b*(1-xi))))
    Bstar = upper(1+rr*v/H+V/(D*H*P**2))
    big = upper((1+W+(1+G+eps)/(D*P))/(H*qmin))
    if f0*big>=F('.28'):
        return 'small'
    av = upper(h*h/(H*H*qmin)*((1+(1+G)/(D*P))**2+
                              (v+(up(V)+up(M))/(D*P**2))**2))
    Lam = upper(max(h*big,(Bstar+up(Bstar*Bstar+4*av))/2))
    o = upper(t/P)
    if 3*o>=1:
        return 'weight'
    a = upper((Lam*K1+3*o*h/(D*H))*cut*(1-fall*y0)*up(max(1,ratio))/(1-3*o))
    if 2*o*a>=1:
        return 'center'
    R = upper((1+o)*a/(1-2*o*a))
    E = upper(((Lam*up(K2)+3*o*h*up(high)/(D*H))/
               ((1-2*o)*(1-2*o*a)))**2*z*ratio)
    X = upper(t*high)
    if R>=F(1,2) or X>=F(1,2):
        return 'spread'
    de = 1-X-(1-2*X)*R
    rho = X*(1+2*R)/(1+R)
    if de<=E or rho>=1:
        return 'energy'
    k = lower(la*P)
    S = lower(k*(1-X*(1+R)/(1-rho/k)))
    if S<F(10,7):
        return 'trace'
    dy = upper((rho/(1-rho))**2)
    dz = upper(4*R**2/(de*(de-E))+dy/k)
    coeff,om,k0 = CASES[0]
    j = lower(coef(1/S,coeff))
    if k<=k0 or dy>=4*j*om or dz>=4*j:
        return 'precision'
    return dict(M=M,activation=act,eps=eps,epsA=epsA,small=f0*big,
                Lam=Lam,R=R,energy=E/de,kdy=dy,dz=dz,ratio=dz/(4*j),
                inv_k=1/k,inv_S=1/S)


def verify():
    assert __debug__
    Bmax = Vmax-F(1,4)+defect
    todo = [(F(0),Bmax,F(0),e,F(0),F(1),0)]
    vol = count = skips = depth = 0
    maxima = {}
    issues = Counter()
    while todo:
        l,h,a,b0,x,y,n = todo.pop()
        v = box(l,h,a,b0,x,y)
        if isinstance(v,dict):
            vol += (h-l)*(b0-a)*(y-x)
            count += 1
            depth = max(depth,n)
            if not v:
                skips += 1
            for k,value in v.items():
                maxima[k] = max(maxima.get(k,0),upper(value))
            if count%5000==0:
                print('progress',count,skips,depth,issues,flush=True)
            continue
        issues[v] += 1
        assert n<48,(l,h,a,b0,x,y,n,v)
        scores = ((h-l)/(h+F('.1')),3*(b0-a),y-x)
        idx = max(range(3),key=scores.__getitem__)
        if idx==0:
            t=(l+h)/2
            todo.extend([(l,t,a,b0,x,y,n+1),(t,h,a,b0,x,y,n+1)])
        elif idx==1:
            t=(a+b0)/2
            todo.extend([(l,h,a,t,x,y,n+1),(l,h,t,b0,x,y,n+1)])
        else:
            t=(x+y)/2
            todo.extend([(l,h,a,b0,x,t,n+1),(l,h,a,b0,t,y,n+1)])
    assert vol==Bmax*e
    print('PASS residual boxes',count,'excluded',skips,'depth',depth,'volume',vol,flush=True)
    for k,v in maxima.items():
        print(k,'<=',-((-v*10**6)//1),'/ 1000000')
    return count,skips,maxima


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    check_scalars()
    verify()
