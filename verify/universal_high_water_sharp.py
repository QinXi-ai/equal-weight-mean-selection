"""Tighter sufficient simplex onset, independent of the finite table CSVs."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run without -O.")

sys.path.insert(0, str(Path(__file__).resolve().parent))
from universal_simplify import cubic_proof, onset


def polynomials(w):
    """w=sqrt(n). Return four polynomials after clearing positive factors."""
    x=F(1,w)
    d=(16*w**3+48*w*w+33*w-64)
    L=d+32-32*w*w
    b=F(L,d)
    e=1-b
    R=4*x*x*b*b/(e*e)
    S=b+F(5,4)*x*x
    h=x*x*(F(4,3)+F(19,6)*x*x/b)
    l=F(5,4)*x*x
    V=d-64*w*w
    Z=(d-64)**2+32*V
    U=2*d*V
    a=F(d*V,(d-64)**2)
    M=F(Z,(d-64)**2)
    B0=R-h-l
    B1=-4*S*M-2*h+2*l
    B2=4*S*a-h-l
    C=S-F(3,2)*h
    C0=C+F(3,2)*R
    C1=2*C
    K=F(15,4)*S*x*x
    coeff=[B0*C0-K,B0*C1+B1*C0,B0*C+B1*C1+B2*C0+2*K,B1*C+B2*C1,B2*C-K]
    scale=1536*w**4*(w*w-1)**2*d*L*(d-64)**2
    assert scale > 0 and Z>0 and U>0 and C>0
    coeff=[v*scale**2 for v in coeff]
    assert all(c.denominator==1 for c in coeff)
    coeff=[int(c) for c in coeff]
    q=sum(c*Z**i*U**(4-i) for i,c in enumerate(coeff))
    r=sum(i*c*Z**(i-1)*U**(4-i) for i,c in enumerate(coeff) if i)
    return coeff[2:]+[4*coeff[2]*q*U*U-r*r]


def monomials(ys,deg):
    """Return deg! times the coefficients in powers of w-11."""
    coeff=[0]*(deg+1)
    fac=factorial(deg)
    basis=[1]
    for i in range(deg+1):
        for j,v in enumerate(basis):
            coeff[j]+=v*ys[0]*fac
        basis=[x-i*y for x,y in zip([0]+basis,basis+[0])]
        fac//=i+1
        ys=[y-x for x,y in zip(ys,ys[1:])]
    assert not any(ys)
    return coeff


def verify():
    raw = list(zip(*(polynomials(w) for w in range(11,11+118))))
    for name,data,deg in zip(("P2","P3","P4","Q"),raw,(40,40,40,116)):
        c = monomials(data[:deg+2],deg)
        assert min(c) >= 0 and c[0] > 0
        for t in (0,1,2,7,11,55,117):
            assert sum(b*t**i for i,b in enumerate(c)) == factorial(deg)*data[t]
        print("PASS",name,"degree bound",deg,"positive coefficients",
              sum(v>0 for v in c),"actual degree",max(i for i,b in enumerate(c) if b))
    print("PASS continuous range sqrt(n)>=11")
    counts = [0,0]
    sizes = []
    for n in range(7,121):
        d = onset(n)
        bound = n*(16*n+33)**2
        x = 32*(d+2)-48*n
        assert x >= 32 and (x-32)**2 < bound <= x*x
        a,_ = cubic_proof(d,n,validate=True)
        b,_ = cubic_proof(d+1,n,validate=True,ray=True)
        assert a and b, (d,n)
        counts[0] += a
        counts[1] += b
        sizes.append(d)
    print("PASS n=7..120, 114 endpoints and 114 rays",counts)
    print("first d in increasing n",*sizes)


if __name__ == "__main__":
    verify()
