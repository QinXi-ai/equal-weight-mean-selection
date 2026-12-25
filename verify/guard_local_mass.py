"""Exact scalar estimates near failure of the one-contrast criterion.

The variables are 1/r and r^2/n.  All interval boundaries are rational.
"""
from fractions import Fraction as F
from math import isqrt, factorial
from guard_contrast import j


SCALE = 10**12


def lower(x):
    return F((x*SCALE)//1,SCALE)


def upper(x):
    return -lower(-x)


def down(x):
    assert x>=0
    return F(isqrt(int((x*SCALE**2)//1)),SCALE)


def up(x):
    return down(x)+F(1,SCALE)


r = F(30)
N = r*r
T = F('.45')*N
C = F('.30')*N
b = F('.936')
kap = F('.87')
beta = F(2,3)/N
g = F('1.90')/r
pair = F('3.61')/N
tau = F('.12')
H = F('15.5')
Vmax = F('10.72')
U = F('.895')
defect = F('.61')/N
e = F('.785')
f0 = F('.18')
cut = F('.12')
fall = F('.25')


def large_share(l,h,x,z,E,u,sig,U0):
    # If s=T/n>1/2 and C/N<=.30 then s>=a. Jensen and sigma exclude this.
    a = 1-F('.415')*z
    assert a>F(1,2) and F('.415')*a>F('.30')
    c = min(F('1.91')*z,sig**2/(sig**2+U0*x))
    if c<a:
        return True
    if x<=0:
        return False
    for i in range(48):
        s0,s1 = a+(c-a)*i/48,a+(c-a)*(i+1)/48
        t0,t1 = s0/z,min(F('1.91'),s1/x)
        if t0>t1:
            continue
        if u*t0+(1-2*h*t1)*down(U0*(1-s1)/t1)<=E:
            return False
    return True


def box(l,h,x,z):
    # Bound r eta.  For a chosen a, floor(a N)/N lies in [a-h^2,a].
    def branch(a):
        p = a-h*h
        D = 1-2*p*l+h**3
        assert a-2*h*h>0 and a*z<1 and 2*a*h<1
        Q = a*D*((1-p*l)*(1-p*x)+a*D*z*z*h*h/4)
        return (a*a-l+a*z*h*D/2+up(Q))/(a-2*h*h)
    E = upper(min(branch(F(i,100)) for i in (63,68,73,78,82)))
    if E>F('1.90')-F('.35')*z:
        return False
    u = 1-z*h*h
    if E/u>F('1.91'):
        return False
    sig = upper(E/(1-2*h*E/u))
    U0 = lower(1-E*h-h*h*(E+sig)**2/((1-E*h)*F('.21')))
    if U0<=F('.84'):
        return False
    def gtest(t):
        assert E>3*t and 1-2*t*h>0
        return t*((E-u*t)/(1-2*t*h))**2/(1-t*z)
    if gtest(F('.38'))>=U0:
        return False
    if not large_share(l,h,x,z,E,u,sig,U0):
        return False
    # C/N>.28, hence U=b-V/C is larger than the next lower bound.
    return gtest(F('.45'))<1-E*h-Vmax*h*h/F('.28')


def verify_grid():
    end = F(2,3)
    todo = [(F(0),1/r,F(0),end,0)]
    area = n = depth = 0
    while todo:
        l,h,x,z,k = todo.pop()
        if box(l,h,x,z):
            area += (h-l)*(z-x)
            n += 1
            depth = max(depth,k)
            continue
        assert k<32,(l,h,x,z,k)
        if 8*(h-l)>z-x:
            w = (l+h)/2
            todo.extend([(l,w,x,z,k+1),(w,h,x,z,k+1)])
        else:
            w = (x+z)/2
            todo.extend([(l,h,x,w,k+1),(l,h,w,z,k+1)])
    assert area==end/r
    print('PASS root and water boxes',n,'depth',depth,'area',area,flush=True)
    return n


def check():
    assert __debug__
    a = F(3,2)
    assert a*up(a)/2+3*a/(2*r)+F(12,5)*up(a)/N+9/r**3<1
    assert 1-g>=b and 1-beta-2*g>=kap
    assert j(1/(b*a*N-1))>F('.21') and F(9,4)/F('.21')<Vmax
    assert F('1.91')/(r-2*F('1.91'))<F('.074')
    assert 2*F('1.91')/r*(1-F('1.91')/r)<tau
    assert F(2)*F('1.074')*tau<1 and beta+F('.074')**2<b*b
    assert (1+2*tau)/(3-2*tau)<F(1,2)
    assert F('.84')/(F('.074')*2)**2>Vmax/b
    assert F('.38')*(1-F('.38')/a)>F('.28')
    assert F('.45')*(1-F('.45')/a)>F('.30')
    assert b-Vmax/C>U and H**2<C*U
    # sigma*r=s*sqrt(U/(C/N)); s<=1-.30/1.91
    assert (1-F('.30')/F('1.91'))**2<F('1.55')**2*F('.30')
    for z in (F(0),F(2,3)):
        assert (F('1.90')-F('.35')*z)**2+z<=pair*N
        assert F('1.55')**2+z<=pair*N
    assert b*T-F(1,2)>1/(4*defect) and H>2
    assert F(3,4)*(1+up(F('.75')/(U*T)))<e
    # Simultaneous sign bounds 10/3. The union of bad events has mass <1/60.
    assert sum(F(50,9)**i/factorial(i) for i in range(18))>240
    # Normalize the two regression equations by sqrt(pair - actual beta).
    assert beta<pair and (1+beta/(pair-beta))**2<2
    # V'<1/4 case. First estimate V to tighten the capture bound.
    M = e/(cut**2*(1-fall*e))
    P = T-M
    assert P>335
    a = 1/(cut*down((1-fall*e)*T*P))
    L = 2*a/f0 + a*a*max(Vmax/(Vmax-F(1,4)),(F(1,4)+f0*f0)/(f0*f0))
    assert 1-e*(1+L/4)>0
    B = defect/(1-e*(1+L/4))
    v = F(1,4)+B
    c = F('1.08')
    assert 1+v*L<c
    assert F(3,4)*(1+up(3*v/(U*T)))<e
    assert F('1.137')*c*e<1-1/(2*H)
    assert up(defect*c*e/(1-c*e))+up(defect)<F('.10')
    assert F(1,2)/F('.44')-1<F('.137')
    assert F(1,2)/F('.40')-1==F('.25')
    assert (F('1.25')*c*e-1)*B<=F('.06')**2-defect
    assert f0+F('.28')**2/4<F('.2')
    print('PASS scalar constants',r**3,'V<',Vmax,'U>',U,'T>',T,'C>',C,
          'small-variance B upper',upper(B),flush=True)
    return verify_grid()


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    check()
