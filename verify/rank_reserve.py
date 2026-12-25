"""Polynomial certificates for the rank-one reserve with two coupled groups."""
from fractions import Fraction as F
from math import comb,lcm
from itertools import product


class Poly(dict):
    def __init__(self,x):
        if not isinstance(x,dict):x={(0,0):F(x)}
        super().__init__((key,val) for key,val in x.items() if val)

    def __neg__(self):
        return Poly({k:-v for k,v in self.items()})

    def __add__(self,b):
        p=self.copy()
        for k,v in Poly(b).items():p[k]=p.get(k,0)+v
        return Poly(p)

    __radd__=__add__

    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b

    def __mul__(self,b):
        if not isinstance(b,Poly):
            return Poly({k:v*b for k,v in self.items()})
        p={}
        for (i,j),v in self.items():
            for (x,y),q in b.items():
                k=i+x,j+y
                p[k]=p.get(k,0)+v*q
        return Poly(p)

    __rmul__=__mul__

    def __pow__(self,k):
        if not k:return Poly(1)
        if k==1:return self
        if k==2:return self*self
        raise ValueError(k)

    def __call__(self,x,y):
        return sum(v*x**i*y**j for (i,j),v in self.items())


def formulas(x,y,h=F(2,9)):
    C=1/(2+2*h)
    n=1+(1+h)*(x+2*y)
    a,b=n-2*x-2*y,n-2*y
    D=n*n-(x+2*y)*n+2*(x+y)*y
    E=n*n*(x*x*a*b+D*(a*b+(x+y)*a+y*b))-2*a*b*D*(x+y)*y
    M=n*n*D*a*b*(D-x*(1-x))
    T=(1+x)**2
    I=n*n*a*b*(D+x*(1+x))**2
    J=T*E
    H=C-x*x*F(1,2)
    # p=z*F, F=H*E/M, w=I/J.
    r=n*n*(M*(M-H*E)*I*T-(1-C)*E*(T*M)**2)
    s=-2*(1-C)*n*n*E*T*M*(I-J)*H
    t=H*H*E*((n*n*E-M)*I*T-(1-C)*n*n*(I-J)**2)
    return I-J,n*n*E-M,r,s,t


def coeffs(polys,right=F(91,100)):
    # Power polynomials under x=right*v/(1+v). The y-variable stays unbounded.
    degree=max(i for p in polys for i,j in p)
    denominator=lcm(*(q.denominator for p in polys for q in p.values()))
    out=[]
    for p in polys:
        p0={}
        for (i,j),v in p.items():
            val=denominator*v
            assert val.denominator==1
            a=val.numerator*right.numerator**i*right.denominator**(degree-i)
            for l in range(degree-i+1):
                key=i+l,j
                p0[key]=p0.get(key,0)+a*comb(degree-i,l)
        out.append(p0)
    return out


def guard():
    assert F(91,100)**2>F(9,11)
    x=Poly({(1,0):F(1)});y=Poly({(0,1):F(1)})
    a,b,r,s,t=formulas(x,y)
    q=coeffs([a])[0]
    assert max(i for i,j in q)==max(j for i,j in q)==8
    # y=z/(4+4z), clearing 4^8 (1+z)^8, and y=1/4+z, clearing 4^8.
    for i in range(9):
        v=[q.get((i,j),0)for j in range(9)]
        for k in range(9):
            assert sum(comb(8-j,k-j)*4**(8-j)*v[j]for j in range(k+1))>=0
            assert sum(comb(j,k)*4**(8+k-j)*v[j]for j in range(k,9))>=0
    qq=coeffs([b])[0]
    assert min(qq.values())>=0
    r,s,t=coeffs([r,s,t])
    keys=set(r)|set(t)|set(s)
    interior=0
    for k in sorted(keys):
        A,B,C=r.get(k,0),s.get(k,0),t.get(k,0)
        assert min(A,A+B+C)>=0
        if B<0<B+2*C:
            assert B*B<=4*A*C
            interior+=1
    print('PASS rank-one reserve c=13/22, w guard',162,'Q',len(qq),
          'quadratics',len(keys),'interior minima',interior,flush=True)


def identities():
    # Independently reconstruct all four signal cells before clearing fractions.
    checks=0
    c=F(13,22)
    for i,j in product(range(1,21),range(0,19)):
        x=F(9*i,200);y=F(j,9)
        n=1+F(11,9)*(x+2*y); t,s=(x+y)/n,y/n
        g=1-2*s-F(2,9)*(t+s);h=1-2*t-F(2,9)*(t+s)
        assert (g,h)==((1+x)/n,(1-x)/n)
        Z=1-c-t-s+2*t*s+(t+s)**2/9
        assert Z==(1-c-x*x/2)/(n*n)>0
        P=1-t-s+2*t*s
        X=(t-s)/P
        cells=[(P,X,0,0),(t*(1-2*s),-1/(1-2*s),1,0),
               (s*(1-2*t),1/(1-2*t),0,1),(2*t*s,F(0),1,1)]
        assert sum(z for z,r,u,v in cells)==1
        assert sum(z*r for z,r,u,v in cells)==0
        assert sum(z*r*u for z,r,u,v in cells)==-t
        assert sum(z*r*v for z,r,u,v in cells)==s
        assert sum(z*u*v for z,r,u,v in cells)==2*t*s
        L2=(1+sum(z*r*r for z,r,u,v in cells)-2*t*s)/P
        Q=L2/(1-h*X)
        w=(1/g+X)**2/L2
        assert (1/h-X)**2/L2>=w>=1 and L2>=(1+X)**2
        D=P*n*n; a=n*(1-2*t); b=n*(1-2*s)
        M=n*n*D*a*b*(D-x*(1-x))
        I=n*n*a*b*(D+x*(1+x))**2; T=(1+x)**2
        J=I/w
        d,e,r0,r1,r2=formulas(x,y)
        assert d==I-J and e==M*(Q-1)
        for z in [F(0),F(3,7),F(1)]:
            p=z*Z*Q
            expected=1-Z*Q+(1-1/Q)*p*p-c*(1+(w-1)*p)**2/w
            assert expected>=0
            assert r0+z*r1+z*z*r2==expected*n*n*M*M*I*T
            checks+=1
    print('PASS independent four-cell signals and cleared reserve identities',checks,flush=True)


def tests():
    if not __debug__:raise RuntimeError('Assertions are required')
    guard()
    identities()


if __name__=='__main__':
    tests()
