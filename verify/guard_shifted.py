"""Rational constants for shifted two-point rounding and a shared slice bound.

Numbers in critical_box are one-sided bounds valid for the closed interval
lo <= E_c/(b B) <= hi.  No optimization or floating-point decision is used.
"""
from fractions import Fraction as F
from guard_contrast import j as one, root
from guard_two_contrasts import coef, CASES


r = F(60)
N = r*r
b = F('.968')
bet = 1/N
g = F('.034')
tau = F('.062')
kap = F('.936')
T = F('.39')*N
C = F('.20')*N
H = F(26)
V = F('10.72')
U = F('.945')
G0 = F('.0266')
D = 1-bet-2*G0
e = F('.768')
c = F('1.11')
cut = F('.065')
floor = F('.18')
defect = F('.70')/N
gamma = F('.9969')
sd = F('10.83')


def prelim():
    # n < 4N/3 is handled by the explicit onset for n>=10.
    a = F(4,3)
    assert a*root(a)/2 + 3*a/(2*r)+F(12,5)*root(a)/N+9/r**3<1
    # eta*r <= 1.90-.38*z by a fixed legal branch.
    x = F('.63')
    assert x*N>3 and 2*x/r<1 and x<a
    assert (x*x+root(x))/(x-2/N)<F('1.90')
    y = 1/N+x/(4*N)
    assert x-y>0
    # Square-root tangent is 1-(x-y) z/2.  Check the linear bound at 0,1.
    assert (x*x+x/(2*r)+root(x)*(1-(x-y)/2))/(x-2/N)<F('1.90')-F('.38')
    th = F('1.91')/r
    assert F('1.90')/(1-bet)<F('1.91') and 1-th>=b
    assert 1-bet-2*F('1.90')/r>=kap
    assert th/(1-2*th)<=g and 2*th*(1-th)<tau
    assert tau*(1+g)<F(1,4) and (bet+g*g)/b**2<1
    assert (1+2*tau)/(3-2*tau)<F(1,2)
    assert one(1/(b*a*N-1))>F('.21') and F(9,4)/F('.21')<V
    assert b-(th+g)**2/(b*F('.21'))>=U
    # T/N>.39. The upper envelope is convex in z and increasing in t here.
    t = T/N
    for z in (F(0), F(1)):
        l = F('1.90')-F('.38')*z
        assert l>3*kap*t
        assert t*(l-kap*t)**2/(1-t*z)<U
    # If C/N < .20, then s>1/2 and s>1-.246 z.
    assert t*(1-C/(N*t))>0 and 1-C/(N*t)>F('.48')
    # For s<=1/2, T/N>=.39 and z<=.75 give C/N>=.39*(1-.75*.39).
    assert t*(1-F('.75')*t)>C/N
    assert F('.246')*(1-F('.75')*F('.246'))>C/N
    for z in (F(0), F('.75')):
        up = (F('1.90')-F('.38')*z)/(1-2*th)
        assert up**2*(C/N)<U*(1-F('.246')*z)**2
    assert H*H<C*U
    # Adjacent half-integer bound, without interpolation of a second derivative.
    assert b*T-F(1,2)>1/(4*defect) and H>2
    assert V>F(1,4)>defect
    assert F(3,4)*(1+root(F('.75')/(b*T)))<e
    vsmall = F(1,4)+defect/(1-c*e)
    assert F(3,4)*(1+root(3*vsmall/(b*T)))<e
    assert F('1.12')*c*e<1-1/(2*H)
    assert root(defect*c*e/(1-c*e))+root(defect)<F('.05')
    assert F(1,2)/F('.45')-1<F('.12')
    assert F('.45')*(1-F('.45'))-F('.10')**2/(4*F('.12'))>F('.2')
    assert gamma**2<=1-defect/floor**2 and 1-c*e>0
    assert floor**2<V*(1-c*e)
    assert floor+F('.28')**2/4<F('.2') and 2*floor<1
    assert 1+3*root(V)<sd
    assert F('1.90')-kap*(T-e/cut**2)/N<=G0*r
    print('PASS onset, water, small variance, peeling and rounding constants',
          'dimension',r**3,'V <',V,'U >',U,'H >',H,flush=True)


def critical_box(lo,hi):
    assert 0<=lo<=hi<=e
    # Peeling uses a constant cutoff relative to max(B, floor^2).
    M = hi/cut**2
    P = T-M
    assert P>1200
    den = 1-hi*V/H**2
    t = max(V/root_low(V-F(1,4)),(F(1,4)+floor**2)/floor)
    assert den>0
    # |delta| <= sqrt(y B M/b)/(P den). Bound W by W_0+V(2|delta|+...).
    W0 = (1/den+2*t/(cut*b*P*den)
          +t**2/cut**2*(1/(b*T*P)+hi/(b*P**2*den**2)*(1+V/H**2)))
    assert W0<c,(lo,hi,float(W0))
    # Two bins on either side of zero. Match at most one edge per vertex.
    m = (1+g)*M
    dev0 = root(12*m)+12
    dev1 = root(F(15,2)*m)+9+m
    L = 2*m+dev0
    corr = (bet+g*g)/b**2*L
    assert corr<1
    a0,a1 = dev0/2+2*root(2*L),dev1/2+2*root(2*L)
    xi = (bet+g*g)*M/b
    assert xi<1
    shift = max(a0,a1)*xi/(1-xi)
    Q = (a0+shift)/b
    W = g*(a1+shift)/b
    eps = bet*Q+g*W
    assert eps+sd/C<1 and 4*tau*(1+g+eps+sd/C)<1
    p = 1-G0
    qmin = 1-eps/(2*p)
    kmin,kmax = p-eps-sd/P,1+g+eps+sd/P
    assert kmin*P>700 and qmin>0
    # q_x=(1+P_x/P_0)/2. For the energy use q_x^2/(k/T_0).
    K1 = qmin/kmin
    K2 = (1+eps**2/(4*p*(p-eps)))/p*(p-eps)/kmin
    f = root(V*(1-c*lo))
    v = g*root(M/(b*(1-xi)))
    w = root(c*V*hi)
    B0 = 1+w*v/H+V/(D*H*P**2)
    big = (1+W+(1+g+eps)/(D*P))/(H*qmin)
    assert floor*big<F('.28')
    av = f**2/(H**2*qmin)*((1+(1+g)/(D*P))**2
                           +(v+(root(V)+root(M))/(D*P**2))**2)
    Lam = max(f*big,(B0+root(B0**2+4*av))/2)
    # Center correction, conversion to a clique, and its precision criterion.
    o = tau/P
    assert o<F('0.00006')
    a = (Lam*K1+3*o*f/(D*H))*cut/(gamma*root_low(1-c*hi)*(1-3*o))
    assert 2*o*a<1
    R = (1+o)*a/(1-2*o*a)
    assert R<F(1,2)
    E = ((Lam*root(K2)+3*o*f*root(kmax)/(D*H))/
         ((1-2*o)*(1-2*o*a)*gamma))**2*((e-lo)/(1-c*lo))
    X = tau*kmax
    assert X<F(1,2)
    d0 = 1-X-(1-2*X)*R
    rho = X*(1+2*R)/(1+R)
    assert E<d0 and rho<1,(lo,hi,float(E),float(d0))
    k = P*kmin
    pmax = X*(1+R)/(1-rho/k)
    S = k*(1-pmax)
    assert S>600 and pmax<1
    A,om,floorK = CASES[0]
    assert floorK<k
    j = coef(1/S,A)
    dy = (rho/(1-rho))**2
    dz = 4*R**2/(d0*(d0-E))+dy/k
    assert dy<4*j*om and dz<4*j,(lo,hi,float(dy),float(dz),float(j))
    return dict(W_ratio=W0,activation=corr,eps=eps,max_state=f*big,
                Lam=Lam,R=R,energy=E/d0,kdy=dy,dz=dz,normalized=dz/(4*j))


def root_low(a):
    y = root(a)-F(1,1<<72)
    assert 0<y and y*y<=a
    return y


def check():
    assert __debug__
    prelim()
    vals = {}
    for i in range(768):
        for key,v in critical_box(F(i,1000),F(i+1,1000)).items():
            vals[key] = max(vals.get(key,(0,-1)),(v,i))
    print('PASS shifted rounding rational boxes',768,'covered',0,e)
    for k,(v,i) in vals.items():
        scaled = -((-v*10**6)//1)
        print(k,'<=',scaled,'/ 1000000','box',i)
    return vals


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    check()
