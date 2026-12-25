"""Outward rational checks of constants in FOUR_LAYERS_ZH.md.
Only the standard library is required.  No simulation, no floating-point bounds.
"""
from fractions import Fraction as F
from audit_effective import up
def check():
    x=F(1,2000)
    N=x**-2
    one=F(1)
    b0=1-F('1.90')*x
    kap=1-1/N-2*(1-b0)
    assert kap>F('.998')
    # n<N uses the explicit regular range.  For n>=N use a legal branch.
    assert F(1,2)+45*x<1
    a=F('.63')
    assert (a*a+a*x/2+up(a*(1+a/(4*N))))/((a-2/N)*(1-1/N))<F('1.90')
    tau=F('3.8')*x
    g=F('1.91')*x
    R=F('1.92')*x
    alpha=1+1/N
    assert (1-b0)/(1-tau)<g
    assert (g+1/N)/(1-g)<R and (1+g)*tau<F('3.81')*x
    assert (g**2+1/N)/(1-g)**2<5/N
    assert 1/(1-2*tau)**2<F('1.008') and 1/(1-2*tau)**3<F('1.012')
    assert alpha**2/(1-g)**3<F('1.004')
    assert 1/(1-g)<F('1.001')
    assert 4*tau<F('.01')
    assert 2*(2*N/24+2)*5/N<1 and 2*N/24+2<N
    print('PASS branch, derivatives, sparse activation')
    # Unconditional spectral estimate.
    l0=(1+4*tau)/3
    assert (1+2*tau*l0+2*tau*l0**2)/3<F('.334')
    assert (1-1/N)**2*((1-F('.334'))**2/F('.334')-1)>F('.327')
    assert F('1.008')**2/F('.327')<F('3.11')
    assert F('3.11')/F('4.11')<F('.757')
    assert (1-1/N)*(1-F('.334'))>F('.665')
    assert (1+2*g)*F(2,3)/(1-2*tau*F('.334'))<F('.67')
    assert F('1.004')*F('.757')*(1+2400/N)<F('.761')
    assert 4*F('1.012')*4/(8*b0**2)<3
    print('PASS spectral and interpolation constants')
    # Close to equal mass, A < n/100.
    Rn=F('1.92')  # n/N at most this
    assert F('1.90')/F('.99')<Rn
    assert F('.99')-g/100>F('.989')
    assert b0*F('.99')-F('1.91')**2*Rn/100>F('.91')
    assert F('1.004')*F('1.008')**2*F('3.8')*F('1.90')<F('7.45')
    assert 1-(1+g+(1+2*g)*tau)**2/(4*(1-1/N))>F('.74')
    assert 2-(1+g)>F('.74')
    assert F('.91')-F('.25')>F('.81')**2
    assert 4*(1+g+2)*tau<1
    assert (up(Rn*N/100)+2)/(F('.989')*N)<F('.001')
    assert (1+F('.001'))/(1-F('.001'))<F('1.003')
    em=F('7.45')*Rn/100
    ratio=F('1.91')*up(Rn/100)/F('.74')
    assert ratio*F('1.003')*F('1.00001')*2*R<F('.001')
    assert em*(1+(F('1.003')*F('1.00001')*ratio)**2)<F('.17')
    print('PASS three possible residual counts or four layers, small anchor')
    # No regression, w>=.006.
    w0=F('.006')
    Pmin=N/24
    assert w0*N/2400>=10
    assert up(F('1.001')/Pmin)+1/Pmin<F('.0025')
    assert (1+F('.0025'))/(1-F('.0025'))<F('1.006')
    assert up(F('1.90')*N)+1<N/100
    D=F('1.00001')*F('1.006')
    assert D*2*R*up(1/(w0*F('.975')))<F('.026')
    assert D**2*F('.761')/F('.975')<F('.795')
    print('PASS unconditioned large variance layers')
    # Low relative variance and integer variance.
    slope=up(F('3.11')*w0)
    assert (b0-w0-slope)/F('.67')>F('1.27')
    assert (1+slope)/F('.665')<F('1.71')
    assert F('1.27')/tau>668
    assert (F('1.27')/F('3.8'))**2>F('.111')
    assert (1-g)*F('.111')>F('.110')
    assert F('.111')*N>2
    assert 1-F(1,2*668)>F('.999')
    assert (1+up(F('3.11')*16/(F('.111')*N)))/F('.665')<F('1.521')
    assert F('1.521')/(2*(1-2*tau)*(1-g)**3)<F('.77')
    assert F('.761')*16/F('15.75')<F('.776')
    assert (1-F(1,668))/alpha>F('.998')
    assert up(w0/(b0-w0))/F('.998')<F('.078')
    assert w0/(1-g)<F('.0061')
    print('PASS small relative variance and equal-profile comparison')
    # Selection bound and regression.
    c=F('1.03')
    cut=F('.028')
    e=F('.776')
    m=F(2220)
    assert e*up(1/(1-c*e))/cut**2<m
    assert 1-c*e>F('.2007')
    Pmin=F('.110')*N
    P0=F('.109')*N
    assert Pmin-m>P0
    row=F('3.81')*x+5*m/N
    assert row<F('.0047')
    assert 1/(1-row)<F('1.005') and row/(1-row)<F('.0048')
    assert 2*(2*m+80)*5/N<1
    assert 1+F('.0048')*3<F('1.02') and 80*(1+F('.0048'))<81
    assert F('1.92')+F('.1')+F('.0048')*3*F('1.92')<F('2.06')
    assert 80*F('1.92')*(1+F('.0048'))<160
    assert F('1.02')+F('1.92')*F('2.06')<5
    assert 81+F('1.92')*160<390
    assert (5*m+390)/N<F('.003')
    shift=(up(F('.0061')/(Pmin*(1-c*e)))+F('.25')/(F('.2')*Pmin))/cut
    assert shift<F('.01')
    assert (1+shift)**2*F('1.005')<c
    assert 3/(1-c*e)<15
    assert 15*c*e<12
    assert F('.25')-3/N>F('.24999')
    assert F('.45')*F('.55')+up(12/N)<F('.24999')
    assert 1/F('.9')-1<F('.12')
    assert F('.45')*F('.55')-F('.1')**2/F('.48')>F('.2')
    assert F('1.12')*c*F('.77')<F('.999')
    assert 1-(3/N)/F('.04')>F('.99998')
    print('PASS adaptive selection, forty intervals, regression and integer slack')
    # State-dependent errors. P0 >= Pmin-m. Relative V/P0 bound uses the tighter w estimate.
    eps=F('.003')
    assert (w0/(1-g))*Pmin/(Pmin-m)<F('.0061')
    err=up(F('.0061')/P0)+1/P0
    assert eps+err<F('.0032')
    assert (1+eps)*(1-eps+err)/(1-eps-err)<F('1.004')
    assert 2*m+80+eps*F('1.9')*N+up(F('.0061')*F('1.9')*N)+1<F('.01')*N
    assert (((1+eps)**2+F('.0061')/P0)/(1-eps)+eps+F('.0061')/((1-eps)*P0))<F('1.014')
    assert F('.078')*up(F('.0061')/P0)/(1-eps)<F('.00001')
    assert up(m*e/(1-c*e))/P0<F('.000214')
    assert F('1.004')*up(1/F('.99998'))<F('1.0041')
    assert F('1.004')*F('.757')*w0<F('.0046')
    assert alpha/(1-R**2)<F('1.00001')
    print('PASS layer normalization, common shift cancellation')
    # Monotone majorants on y=E_I/B in [0,.776].  Upper end for multiplier,
    # lower end for the decreasing remaining-energy fraction.
    max_energy=max_sup=F(0)
    for i in range(776):
        t=F(i,1000)
        y=t+F(1,1000)
        M=y*up(1/(1-c*y))/cut**2
        L=(F('2.06')*M+160)*x
        A=F('1.00001')*(F('1.0041')*(1+F('.078')*R*up(F('1.005')*M)+F('.00001')*L)
                       +F('1.014')*L*2*R/cut)
        max_energy=max(max_energy,A*A*(e-t)/(1-c*t))
        max_sup=max(max_sup,A*(cut+F('.000214')))
    assert max_energy<F('.793') and max_sup<F('.0332')
    assert max_energy+F('.0046')<F('.798')
    print('PASS intervals',776,'energy < 0.793 and maximum < 0.0332')
    # Fixed-size decomposition criterion.
    ratio=(1+R**2)/(1-R**2)
    om=F('3.81')*x*ratio/Pmin if Pmin<N/24 else F('3.81')*x*ratio/(N/24)
    assert om<F('.00000002')
    assert F('.0332')/(1-3*om)<F('.034')
    assert F('.798')*ratio/(1-2*om)**2<F('.799')
    assert ((2*R/(1-R**2))**2+F('.034')**2)/F('.966')**2<F('.00125')
    assert F('1.0032')*F('3.81')*F('1.034')*ratio/(1-F('.034')*om)<4
    assert F('1.0032')*ratio/(1-F('.034')*om)/(1-R**2)**2<F('1.004')
    assert F('.799')*F('1.004')/F('.966')<F('.831')
    R2=F('.00125')
    l=32
    A=1/((1-R2)*(1-F(1,l)))
    B=A/(1-F(1,l))
    D=4*A*R2
    v=F(48,11)*(4*B*R2+D**2)/(1-D)**2
    om=(B+4*A*A*R2)/(1-D)/(1-v)
    assert D<1 and v<1 and om<F('1.104')
    assert F(2,100)+2*om*R2<1
    final=F('1.104')*F('.831')+(l+1)*4*x
    assert final<1
    print('PASS fixed-size criterion',final,'< 1')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use normal Python')
    check()
