"""Outward rational bounds in SHARED_LAYERS_ZH.md.
No floating point, simulation or optimized (-O) execution.
"""
from fractions import Fraction as F
from audit_effective import up

f=F
r=F(200)
N=r*r
a=F('.63')
th=F('1.9')/r
g=F('1.94')/r
R=F('1.97')/r
p=F('3.84')/r
b=1-th
kappa=1-1/N-2*th
alpha=1+1/N
tau=2*th
ratio=(1+R**2)/(1-R**2)
fac=alpha/(1-R**2)
cut=F('.06')
e=F('.759')
c=F('1.155')
Pmin=F('.415')*N
Cmin=F('.159')*N
ell=F(76)
vcut=F(320)
def up4(x):
    k=10**10
    return F(-((-x*k)//1),k)
def groups(x):
    D=2*x/(1-x)
    v=F(12,11)*(4*x/(1-x)+D**2)/(1-D)**4
    assert D<1 and v<F(4,9)
    return 1/((1-x)**2*(1-D)*(1-v)),1+2/(1-v)
def clique(P0,eps,sup,energy):
    # RHS sup and weighted square sum plus E_1. eps bounds |k/P0-1|.
    om=p*ratio/P0
    assert P0*(1-eps)>100 and om<F('.00001')
    v=up4(sup/(1-3*om))
    energy=up4(energy*ratio/(1-2*om)**2)
    x=up4(((2*R/(1-R**2))**2+v*v)/(1-v)**2)
    assert x<F(1,50)
    W,L=groups(x)
    mx=up4((1+eps)*p*(1+v)*ratio/(1-v*om))
    E=up4(energy*(1+eps)*ratio/(1-v*om)/(1-R**2)**2/(1-v))
    cost=2*max(1/(P0*(1-eps)),W*x)
    val=up4(W*E+(L+cost)*mx)
    return tuple(map(up4,(val,sup,energy,v,x,mx,E,W,L)))
def summarize(name,z):
    print('PASS',name,'upper bounds in units of 1e-6',*(int(-(-v*10**6//1)) for v in z),flush=True)
    assert z[0]<1
def basic():
    assert F('.5')+45/r<1 and a*N>3 and 2*a<r
    # Normalized branch upper bound for eta*r, then theta*r.
    t1=(a*a+up(a))/(a-2/N)
    t2=((a-1/N-a/(4*N))*a/up(a)/2-a/(2*r))/(a-2/N)
    assert t1/(1-1/N)<F('1.90') and t2>F('.38')
    assert kappa>F('.98') and th/(1-tau)<g and (g+1/N)/(1-g)<R
    assert tau*(1+g)<p and 4*tau<F('.08')
    assert (g*g+1/N)/(1-g)**2<5/N and (g*g+1/N)/b**2<F('4.9')/N
    assert (2*F('.095')*N+2)*5/N<1
    assert 1-F('.095')/b>4*tau
    assert 4*F('1.90')**3/(27*kappa*b)<F('1.05')
    assert 1/(1-2*th)**5<F('1.11')
    assert 4*F('1.11')*4/(8*b*b)<3
    assert F(3,4)*alpha**2/b**3<F('.773')
    assert (2+1/N)/b<F('2.03')
    groups(F(1,50))
    print('PASS branch, maximum, curvature, spectral and sparse bounds')
def small():
    delta=F('.04')
    pmin=(1-delta*(1+g))*N
    assert b*(1-delta)-g*g*delta*N>F('.80')
    assert pmin>F('.959')*N
    assert 1-(1+g+(1+2*g)*tau)**2/(4*(1-1/N))>F('.73')
    assert 2-(1+g)>F('.73') and 1/(1+g)*F('.80')>F(1,4)
    assert F('.80')-F('.25')>F('.73')**2
    assert 4*(1+g+2)*tau<1
    e1=alpha**2/b**3*tau*th/(1-2*tau)**2*delta*N
    assert e1<F('.33')
    err=(up(delta*N)+2)/pmin
    B=fac*(1+err)/(1-err)*g*up(delta*N)/F('.73')
    out=clique(pmin,err,B*2*R,e1*(1+B**2))
    summarize('small anchor',out)
def large():
    P0=F('.095')*N
    err=up(1/(b*P0))+1/P0
    B=fac*(1+err)/(1-err)*up(vcut/(vcut-F('.25')))
    e1=F('.75')*(1+F('2.03')/P0)
    out=clique(P0,err,B*F('1.05')/up(vcut-F('1e-15')),e1*B*B)
    assert up(vcut-F('1e-15'))**2<vcut
    assert F('.04')*N>1 and 4*(1+g+2)*tau<1
    summarize('large variance',out)
def critical():
    t=F('.095')*F('.04')/(F('.095')+F('.04'))
    for _ in range(4):
        u=(b-vcut/(N*t))/(g*g*N)
        assert 0<u<1
        t=F((10**6*u/(1+u)**2)//1,10**6)
    assert t*N>Cmin
    w=vcut/Cmin
    assert w<F('.051') and b-w>F('.939')
    T=F('.42')
    for l in (0,1):
        assert T*(F('1.90')-F('.98')*T-F('.38')*l)**2/(1-T*l)<F('.939')
        assert F('1.90')-F('.38')*l>3*F('.98')*T
    assert T*b*N>Pmin
    H=F('77.1')
    assert H**2<F('.939')*Cmin and (H-1)/alpha>ell
    assert H>4*th and 1-1/(2*H)>F('.993')
    assert F('.75')+(F('.773')-F('.75'))*w+F('.75')/b*up(F('.75')/Pmin)<e
    print('PASS lower bounds C,T,P,H and critical energy')
def mass(y):
    # Right Riemann sum divided by the interval length.
    return up4(sum(1/(1-c*y*j/32) for j in range(1,33))/(32*cut**2))
def regression():
    B=mass(e)
    m=e*B
    assert m<530 and c*e<1
    z=F('4.9')*m/N
    sp=(1+g)/(b*(1-z))
    assert F('.251')/(F('.2')*cut)<18*up(B)
    for v in [F('.251'),vcut]:
        assert v*v<18**2*(v-F('.25'))
    assert sp*(1+18*up(B)/Pmin)**2<c
    assert 1-1/(2*F(77))>F('.993')>F('1.12')*c*e
    assert F('.25')-3/N>F('.2499')
    assert F('.75')/b*(b+up(3*(F('.25')+3/(N*(1-c*e)))/Pmin))<e
    assert F('.05')-up(3*c*e/((1-c*e)*N))>up(3/N)
    assert 1/F('.90')-1<F('.12')
    assert F('.45')*F('.55')-F('.10')**2/F('.48')>F('.2')
    print('PASS regression W and integer remainder, M < 530, relative W bound <',up4(sp*(1+18*up(B)/Pmin)**2))
def intervals():
    maxima=None
    maxq=maxs=maxL=maxM=F(0)
    for i in range(759):
        t=F(i,1000)
        y=t+F(1,1000)
        m=up4(y*mass(y))
        z=up4(F('4.9')*m/N)
        s2=up4((1+g)/(b*(1-z)))
        # q=8 equal intervals per sign for g_i, followed by a matching.
        q=8
        d0=up4(up(6*q*m)+6*q)
        d1=up4(up(m*(q+1)*(2*q+1)/q)+3*(q+1)+2*m/q)
        L=up4(2*m+d0)
        assert L*5/N<1
        U0=d0/2+2*up(2*L)
        U1=d1/2+2*up(2*L)
        z0=max(U0,U1)*z/(1-z)
        Q=up4((U0+z0)/b)
        G=up4(g*(U1+z0)/b)
        LX=up4(G+Q/N)
        eps=up4((Q+G)/N+R*LX)
        maxq=max(eps,maxq)
        assert eps<F('.03')
        maxL=max(maxL,L)
        maxM=max(maxM,m)
        # Realized count bound follows from |q_i^x/p_i-1| <= eps.
        assert L+eps*F('1.9')*N+19<Cmin
        assert 4*(1+g+(L+eps*F('1.9')*N+19)/Cmin)*tau<1
        P0=Pmin-m
        lo=1-eps
        hi=1+eps
        sd=up4(up(vcut)+1)
        err=up4(eps+sd/P0)
        f=up4(up((vcut-F('.25')+3/N)*(1-c*t)))
        assert f>F('.2') and lo*P0>vcut
        shift=up4(up(m*y/(1-c*y))/P0)
        lv=up4(R*up(m*s2))
        dev=up4(eps+vcut/(lo*P0**2))
        zbar=up4(1+(up(c*y*vcut)+vcut/(lo*P0))*lv/ell)
        T1=up4(hi**2+vcut/P0**2)
        sup=up4(f/P0*zbar+f/ell*(T1/lo+dev)*LX)
        avg=up4(f/P0*zbar+f/ell*(hi+dev)*lv)
        coef=up4(hi*(lo+sd/P0)/(lo-sd/P0)*up(1/(1-3/N/F('.04'))))
        D=up4(fac*max(sup,avg+(f/P0+coef)*zbar))
        maxs=max(sup,maxs)
        assert D>=1
        out=clique(P0,err,up4(D*(cut+shift)),up4(D*D*(e-t)/(1-c*t)))
        maxima=out if maxima==None else tuple(map(max,zip(maxima,out)))
    summarize('critical 759 intervals, separate maxima',maxima)
    print('PASS M,L,q-error,base sup upper bounds',maxM,maxL,maxq,maxs)
    n=64000
    # p=floor(n/2) gives p(n-p)>=(n^2-1)/4 and the lower bound increases.
    assert 4*(200**3)**2<(n-1)*(n*n-1)
    print('PASS onset lower bound for n>=64000')
def check():
    if not __debug__:raise RuntimeError('Use normal Python')
    basic()
    small()
    large()
    critical()
    regression()
    intervals()
if __name__=='__main__':
    check()
