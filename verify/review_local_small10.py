"""Rational check of the small conditional variance estimate for r >= 8.

Each case uses one proved row of review_local_mass.py.  This does not
verify exception sampling, support conditions or residual decomposition.
Use 'uniform' for the single 8 <= r < infinity proof with a variable cut.
"""
from fractions import Fraction as F
from math import prod
from sys import argv

from review_local_mass import branch, ceil, down, floor, spec, up


cases = {8: (9, F('.15')), 9: (10, F('.13')), 10: (15, F('.12'))}
f = F('.18')
fall = F('.25')
k = F('.215')


def box(a,h,x,z,l,v,B0,B1,c,cut,goal,uniform=False):
    """Bounds in a box for (1/r, N/n, T/N, B).

    Returns an empty tuple if ruled out, None if further subdivision
    is needed, or lower T_0 and upper M/T, W/D on remaining boxes.
    """
    E=branch(a,h,x)
    u=1-z*h*h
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
    if uniform:
        A=min(A,F(1,2)+F(3,2)*h*up(3*(F(1,4)+B1)/(U*l)))
    cap=F(1)
    if a>0:
        kap=1-2*a*Elow
        Hkap=up(cmax*Uup)*kap/a
        cap=min(cap,ceil(B1/(2*U)+up(B1*(Hkap/(2*U**2)+A/U)+(B1/(2*U))**2)))
    assert cap>0
    rho=(A+1)/2
    yD=(A+cap)/2
    y=min(yD,c['e'])
    if B0:
        y=min(y,F(3,4)+F(3,16)/B0)
    if uniform:
        # True cut >= min(.12,alpha).  cut^2*T is bounded below
        # by min(.12,h)^2*l/h^2, even in boxes touching alpha=0.
        cut=min(cut,h)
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
        y=min(y,Drel*yD,ceil((1+A)*Qrel/(1+Qrel*B0*a*a/(Uup*m))))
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
    if uniform:
        from review_peel import prefix
        frac=prefix(ceil(Uup*m0/T),cut,T,Uup,AU,y,Qrel,B1,f)
    else:
        # Second bound retains the coupling between U/T and rho.
        G=min(Gmax,up(Uup*chi/l))
        assert G>0
        yy=min((1-ch0+E*ch0/G)/2,c['e'])
        frac=ceil(min(Uup*m0/T,G**2*h*h*mass(yy)/ch0))
    P=floor(T*(1-frac))
    if P<1:
        return None
    r2=ceil(min(m0,frac*T/U)/(T*P))
    if r2>=4:
        return None
    def loss(t,isB=False):
        # Upper W/D' for t >= E_c/(UD'), with D'=D_V or B.
        rr=ceil(t/(cut*cut*(1-fall*y)*max(B0,f*f)*T*P))
        if uniform and isB and B0:
            rr=min(rr,ceil(r2/B0))
        co=1/(1-r2/4)
        def signed(r,j):
            return r+max(t/j,F(1,2))/(2*U*P)+(1+(r/j)**2)*rr/16
        return ceil(co*min((up(t)+up(rr)/4)**2,signed(rho,F(1)),signed(yD,cap)))
    if (1-loss(y,True))*B0>defect:
        return P,frac,F(0)
    wD=loss(yD)
    if uniform:
        wD=ceil(wD/(1-h/(2*max(c['H'],down(cmin*U)))))
    if wD<goal:
        return P,frac,wD
    return None


def verify(R,uniform=False):
    assert __debug__
    c=spec(R)
    end,cut=cases[R]
    if uniform:
        assert R==8
        cut=F('.12')
    delta=c['defect']/R**2
    H=c['H']*R
    assert F('1.90')/(1-c['z']/R**2)<2
    assert c['Vmax']-F(1,4)+delta<F('10.5')
    assert c['tau']<1 and 0<delta<F(1,4) and H>2
    q=1/(4*k)-1
    assert q/(1+q)==1-4*k
    assert F('.21')+(F(1,4)-F('.21'))*F('.35')**2<=k
    for d in (F(1,2)-2*k,F(1,2)):
        assert F(1,4)-k-q*(F(1,2)-d)**2>=4*delta*d
    goal=4*k if uniform else 4*k*(1-1/(2*H))
    assert 0<goal<1
    start=((F(0) if uniform else F(1,end),F(1,R)),(F(0),c['z']),
           (c['T'],F(2)),(F(0),F('10.5')))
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
        val=box(a,h,x,z,l,v,B0,B1,c,cut,goal,uniform)
        if val is not None:
            depth=max(depth,d)
            total+=volume(b)
            if val:
                P,M,W=val
                assert all(isinstance(t,F) for t in val)
                Pmin=min(Pmin,P)
                Mmax=max(Mmax,M)
                Wmax=max(Wmax,W)
                passed+=1
            else:
                excluded+=1
            continue
        assert d<54 and seen<100000,(R,b,d)
        weights=(8*(h-a),F('.7')*(z-x),v-l,F('.3')*(B1-B0)/(B1+F('.06')))
        if uniform:
            weights=(4*(h-a),(z-x)/4,v-l,F('.15')*(B1-B0)/(B1+F('.06')))
        i=max(range(4),key=weights.__getitem__)
        lo,hi=b[i]
        mid=(lo+hi)/2
        for p in ((lo,mid),(mid,hi)):
            todo.append((b[:i]+(p,)+b[i+1:],d+1))
    assert passed and total==volume(start) and seen+1==2*(passed+excluded)
    assert Pmin>=1 and 0<Mmax<1 and 0<Wmax<goal
    label="r >= 8, cut >= min(.12,1/r)" if uniform else f"{R} <= r <= {end}, cut >= {cut}"
    metric="W/[D(1-1/(2H))]" if uniform else "W/D"
    print("PASS",label,"boxes",passed+excluded,
          "excluded",excluded,"depth",depth,"volume",total,flush=True)
    print("per 1e6: lower T0",int(Pmin*10**6),
          "upper M/T",-int((-Mmax*10**6)//1),
          "upper",metric,"if V'<1/4",-int((-Wmax*10**6)//1),
          "goal",goal,"k",k,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    for R in (argv[1:] or sorted(cases,reverse=True)):
        if R=='uniform':
            verify(8,uniform=True)
        else:
            verify(int(R))
