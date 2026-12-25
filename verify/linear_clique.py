"""Rational fixed-size test for weights x_i x_j (1+r_i+r_j).

All inputs are exact.  Passing gives a sufficient condition using the two
contrast theorem.  This is not a numerical solver for the clique coefficients.
"""
from fractions import Fraction as F
from guard_two_contrasts import coef, CASES, U


def osc(v):
    return max(v)-min(v)


def parameters(k, x, r):
    assert __debug__ and type(k) is int and 2<=k<len(x)==len(r)
    assert all(type(t) in (int,F) for t in list(x)+list(r)) and min(x)>0
    x = [F(t,sum(x)) for t in x]
    mean = sum(t*w for t,w in zip(x,r))
    assert 1+2*mean>0
    r = [(w-mean)/(1+2*mean) for w in r]
    assert min(r)>F(-1,2)
    y = [t*(1+w) for t,w in zip(x,r)]
    z = [w/(1+w) for w in r]
    rho = [k*t*(1-v*v) for t,v in zip(y,z)]
    assert max(rho)<1
    B = sum(t*a for t,a in zip(y,rho))
    L = 1-B/k
    p = [t*(k-a)/L for t,a in zip(y,rho)]
    assert sum(p)==k and min(p)>0 and max(p)<1
    S = k-sum(t*t for t in p)
    D = [k*t*(1-a)/L for t,a in zip(y,rho)]
    Z = [v/(1-a) for v,a in zip(z,rho)]
    Y = [1/(1-a)-1/(1-B) for a in rho]
    assert not sum(t*v for t,v in zip(D,Z))
    assert not sum(t*v for t,v in zip(D,Y))
    A0 = F(k-1,k)*L
    B0 = F(k-1,k*k)*(1-B)
    EZ = A0*sum(t*v*v for t,v in zip(D,Z))
    EY = B0*sum(t*v*v for t,v in zip(D,Y))
    cross = sum(t*v*w for t,v,w in zip(D,Z,Y))
    neg = B0/(1+EY)
    Delta = 1-EZ+A0*neg*cross*cross
    assert Delta>0
    pos = A0/Delta
    R = [v-neg*cross*w for v,w in zip(Z,Y)]
    dz,dy = pos*osc(R)**2,neg*osc(Y)**2
    cases = []
    if S>=1/U:
        for a,w,floor in CASES:
            j = coef(1/S,a)
            if dz<=4*j and dy*max(floor,min(k,len(x)-k))<=4*j*w:
                cases.append((a,w,floor))
    return dict(k=k,x=x,r=r,y=y,z=z,rho=rho,B=B,L=L,p=p,S=S,D=D,Z=Z,Y=Y,
                A0=A0,B0=B0,EZ=EZ,EY=EY,cross=cross,neg=neg,Delta=Delta,
                pos=pos,R=R,dz=dz,dy=dy,cases=cases)


def passes(k, x, r):
    if not __debug__:
        raise RuntimeError("Run without -O")
    try:
        return bool(parameters(k,x,r)['cases'])
    except AssertionError:
        return False
