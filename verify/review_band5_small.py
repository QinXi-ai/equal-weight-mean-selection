"""Small-variance branch on the residual sector for r between 5 and 6."""
from fractions import Fraction as F
from functools import lru_cache
from math import prod
from sys import argv
import review_band5 as profile
import review_local_small10 as old


def exact(q):
    return F(int(q.numerator),int(q.denominator))


@lru_cache(8192)
def branch(a,h,x):
    return exact(profile.branch(profile.F(a),profile.F(h),profile.F(x)))


def box(a,h,x,z,l,v,B0,B1,c,cut,goal):
    """Bounds in a box for (1/r, N/n, T/N, B).

    Returns an empty tuple if ruled out, None if further subdivision
    is needed, or lower T_0 and upper M/T, W/D on remaining boxes.
    """
    from review_peel import prefix
    from review_local_mass import floor,ceil,down,up
    f,fall=F(".18"),F(".25")
    E=branch(a,h,x)
    u=floor((1-z*h*h)/(1-z*h*h*a*l))
    b=max(c['b'],1-h*E)
    chi=1-l*x
    if l>=E/u or chi<=0:
        return ()
    m=min(v,E/u)  # upper T/N
    assert u>2*h*E and 1-2*h*m>0
    arg=m if x==0 else max(l,min(m,1/(2*x)))
    cmax=arg*(1-x*arg)
    if cmax<c['C']:
        return ()
    ch0=max(c['C']/m,1-m*z)
    cmin=max(c['C'],min(l*(1-l*z),m*(1-m*z)))
    if ch0>chi or cmin>cmax:
        return ()
    # U = b - V/C.  Jensen gives G <= g(T/d).
    defect=c['defect']*h*h
    U=floor(max(c['U'],b-(F(1,4)+B1)*h*h/cmin))
    Elow=floor(u*l+(1-2*h*m)*down(U*ch0/m))
    bmax=1-a*Elow
    Gmax=ceil((E-u*l)/(1-2*h*l))  # upper r*G
    w=E
    if l*z<1:
        w=min(w,(E-u*l)/(1-l*z))
    w=ceil(w/(1-2*h*m))
    Uup=ceil(min(bmax-a*a*(F(1,4)+B0-defect)/cmax,cmax*w*w,m*Gmax**2/ch0))
    if Uup<U or E<Elow:
        return ()
    # Bound A_real=H(eta-G)/U via the concavity in chi.
    av=E*up(m/U)
    q=min(chi,max(ch0,av*av/4))
    A=ceil(min(av*up(q)-q,E*up(cmax/U)-ch0))
    if A<0:
        return ()
    A=min(A,F(1,2)+F(3,2)*h*up(3*(F(1,4)+B1)/(U*l)))
    cap=F(1)
    if a>0:
        kap=1-2*a*Elow
        Hkap=up(cmax*Uup)*kap/a
        cap=min(cap,ceil(B1/(2*U)+up(B1*(Hkap/(2*U**2)+A/U)+(B1/(2*U))**2)))
    assert cap>0
    cap=min(cap,c["S"])
    rho=(A+1)/2
    yD=(A+cap)/2
    y=min(yD,c['e'])
    if B0:
        y=min(y,F(3,4)+F(3,16)/B0)
    if B1>0:
        Drel=F(1)
        if a>0 and B0>0:
            # H_eq^2 - H^2 = T^2 (g(T/d)^2-G^2).
            Drel=min(F(1),ceil((m/a)**2*(Gmax**2-U*ch0/m)/B0))
            if Drel<=0:
                return ()  # Only D>0 is being checked.
        # Q=H(H_eq-H), with Q/B increasing in D/B and decreasing
        # in B when D/B is held fixed.  The surrogate bound is
        # E/U <= (1+A)Q/(1+Q/(UT)).
        Qrel=ceil(Drel/(1+down(1+Drel*B0*a*a/(cmax*Uup))))
        y=min(y,Drel*yD,ceil((1+A)*Qrel/(1+Qrel*B0*a*a/(Uup*m))),ceil((1+A)*c["S"]*Qrel))
        # For a_real*U use E_0 sqrt(t*chi*U)-chi*U.
        du=min(chi*Uup,max(ch0*U,E*E*m/4))
        AU=ceil(min(A*Uup,E*up(m*du)-du))
        if AU<0:
            return ()
    assert 0<y<=yD<=rho and y<1
    def mass(t):
        return t/(cut*cut*(1-fall*t))*min(F(1),B1/(f*f))
    m0=ceil(mass(y))
    T=l/(h*h)
    frac=prefix(ceil(Uup*m0/T),cut,T,Uup,AU,y,Qrel,B1,f)
    if frac>0:
        # Second bound retains the coupling between U/T and rho.
        G=min(Gmax,up(Uup*chi/l))
        assert G>0
        yy=min((1-ch0+E*ch0/G)/2,c['e'])
        frac=min(frac,ceil(G**2*h*h*mass(yy)/ch0))
    P=floor(T*(1-frac))
    if P<1:
        return None
    r2=ceil(min(m0,frac*T/U)/(T*P))
    if r2>=4:
        return None
    def loss(t,isB=False):
        # Upper W/D' for t >= E_c/(UD'), with D'=D_V or B.
        rr=ceil(t/(cut*cut*(1-fall*y)*max(B0,f*f)*T*P))
        if isB and B0:
            rr=min(rr,ceil(r2/B0))
        co=1/(1-r2/4)
        def signed(r,j):
            return r+max(t/j,F(1,2))/(2*U*P)+(1+(r/j)**2)*rr/16
        return ceil(co*min((up(t)+up(rr)/4)**2,signed(rho,F(1)),signed(yD,cap)))
    if (1-loss(y,True))*B0>defect:
        return P,frac,F(0)
    wD=loss(yD)

    if wD<goal:
        return P,frac,wD
    return None


def verify(data,R,end,left,right,nominal,actual,rate=F('.29'),fixed=None):
    R,end,left,right,nominal,actual,rate=map(F,(R,end,left,right,nominal,actual,rate))
    c={k:exact(v) for k,v in data.items()}
    if fixed is None:
        assert 5<=R<end<=6 and F('.787')<=left<right<=F('.856')
    else:
        d,n=fixed
        assert ((4<=R<end<=5 and F('.78')<=left<right<=F('.94')) or
                (5<=R<end<=6 and F('.787')<=left<right<=F('.856')))
        assert R**3<=d<=end**3 and (left*n)**3<=d*d<=(right*n)**3
        assert 64<=d<216 and 3<=n<d
    amax=(old.up(1+c['etaR']**2/(c['U']*left))-1)/2
    c['e']=min(c['e'],old.ceil((1+amax)*c['S']/2))
    assert nominal>0 and actual>=nominal and 0<=rate<1 and 0<c['e']<1
    assert actual**2*(1-rate*c['e'])>=nominal**2*(1-old.fall*c['e'])
    assert actual*(1-rate*c['e'])>=nominal*(1-old.fall*c['e'])
    delta=c['defect']/R**2
    H=max(F(1),c['H']*R)
    k=F('.208')
    assert F('.18')+(F(1,4)-F('.18'))*F('.63')**2<=k
    assert c['etaR']/(1-right/R**2)<2
    assert max(c['peak'],c['V'])-F(1,4)+delta<F('10.5')
    assert c['tau']<1 and 0<delta<F(1,4)
    q=1/(4*k)-1
    for d in (F(1,2)-2*k,F(1,2)):
        assert F(1,4)-k-q*(F(1,2)-d)**2>=4*delta*d*(1-d)
    # The interval minimum lies at an endpoint. The derivative is
    # (1-2d)*(q-4*delta), with fixed sign on the interval.
    testmin=F(1)
    worst=F(0)
    start=((1/end,1/R),(left,right),(c['T'],F(2)),(F(0),F('10.5')))
    def volume(b):
        return prod(v-u for u,v in b)
    todo=[(start,0)]
    seen=passed=excluded=depth=0
    total=F(0)
    Pmin,Mmax,Wmax=F(10**6),F(0),F(0)
    while todo:
        b,d=todo.pop()
        seen+=1
        a,h,x,z,l,v,B0,B1=(t for pair in b for t in pair)
        # Use the exact quadratic from the cell containing P
        # even if P_* lies in an adjacent cell.
        goal=4*k*max(1-1/(2*H),min(1-2*delta/H,
                                      1-(1-4*k)/(2*H)-B1/(4*H**2)))
        val=box(a,h,x,z,l,v,B0,B1,c,nominal,goal)
        if val is not None:
            depth=max(depth,d)
            total+=volume(b)
            if val:
                P,M,W=val
                assert all(isinstance(t,F) for t in val)
                Pmin=min(Pmin,P)
                Mmax=max(Mmax,M)
                Wmax=max(Wmax,W)
                if W:
                    assert W<goal
                    testmin=min(testmin,goal)
                    worst=max(worst,W/goal)
                passed+=1
            else:excluded+=1
            continue
        if d>=54 or seen>=100000:
            print('FAIL small',R,end,nominal,actual,'depth',d,'seen',seen,
                  tuple(round(float(t),8) for p in b for t in p),flush=True)
            return False
        sizes=(8*(h-a),F('.7')*(z-x),v-l,F('.3')*(B1-B0)/(B1+F('.06')))
        i=max(range(4),key=sizes.__getitem__)
        low,high=b[i]
        mid=(low+high)/2
        for pair in ((low,mid),(mid,high)):
            todo.append((b[:i]+(pair,)+b[i+1:],d+1))
    assert total==volume(start) and passed and seen+1==2*(passed+excluded)
    assert Pmin>=1 and 0<Mmax<1 and 0<Wmax<4*k and 0<worst<1
    print('PASS small',R,end,left,right,nominal,actual,rate,'e',c['e'],
          'leaves',passed+excluded,'excluded',excluded,'depth',depth,'volume',total,
          'k',k,'H',H,flush=True)
    print('outward millionths',{'T0':int(Pmin*10**6//1),'M/T':-int((-Mmax*10**6)//1),
          'W/D':-int((-Wmax*10**6)//1),'goal minimum':int(testmin*10**6//1),
          'ratio':-int((-worst*10**6)//1)},flush=True)
    return True


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    profile.preliminary()
    r,s,x,z,wd=argv[1:6]
    data=profile.verify(r,s,x,z,wd)
    assert data
    tests=argv[6:] or ['.16']
    good=[verify(data,r,s,x,z,t,'.185') for t in tests]
    if not all(good):raise SystemExit(1)
