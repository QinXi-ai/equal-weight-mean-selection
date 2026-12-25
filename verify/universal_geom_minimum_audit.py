"""Integer interpolation proof for the regular cells with a retained minimum.

This second implementation does not import the search or interval routines.
The water energy is evaluated via n*s*g(t)+y*(g(y)+s)*(g(y)-g(t)).
"""
from csv import reader
from fractions import Fraction as F
from math import comb, factorial, isqrt, lcm
from pathlib import Path


def lagrange(n):
    # Map samples at j=0,...,n to the coefficients of
    # n! (1+u)^n P(u/(1+u)).  All resulting multipliers are integers.
    matrix=[]
    for j in range(n+1):
        p=[(-1)**(n-j)*comb(n,j)]
        for i in range(n+1):
            if i!=j:
                p=[(1-i)*a-i*b for a,b in zip([0]+p,p+[0])]
        matrix.append(tuple(p))
    rows=tuple(zip(*matrix))
    assert [sum(row) for row in rows]==[factorial(n)*comb(n,k) for k in range(n+1)]
    return rows


def lift(A,Q):
    return tuple(tuple(sum(a*b for a,b in zip(row,column)) for column in zip(*Q))
                 for row in A)


def left(A):
    n=len(A)-1
    return tuple(tuple(sum(col[i]*comb(n-i,j-i) for i in range(j+1))
                       for col in zip(*A)) for j in range(n+1))


def certify(Q):
    stack=[(Q,0)]
    count=top=0
    while stack:
        P,h=stack.pop()
        if all(min(row)>=0 for row in P):
            count+=1
            top=max(top,h)
            continue
        assert h<50 and all(P[i][j]>=0 for i in (0,-1) for j in (0,-1))
        # Swap the axes at every step.  The right child first takes a
        # reciprocal, so the two charts cover the whole positive half-line.
        for a in (P,P[::-1]):
            stack.append((tuple(zip(*left(a))),h+1))
    return count,top


def points(d,n):
    r=d+1
    b=F(r-n,d)
    theta=F(n,r)
    beta=b/n
    T=n*b
    assert n>=12 and 0<theta<F(1,2) and T>=F(5,2)
    # The high-label split uses the coarser bound of Section 13.
    assert 2*b-1-beta>0 and (d+1)*theta==n and 2*(1-theta)**2>=1
    root=F(isqrt(isqrt((T.numerator<<160)//T.denominator)),1<<40)
    assert root**4<=T<(root+F(1,1<<40))**4
    H=F(4,3)+F(19,2)/(T*root)
    coeff=(4*b*b,-4*b*(1+F(5,4)/T)/r,-H,-F(5,4))
    m=lcm(*(x.denominator for x in coeff))
    a,c,h,p=[int(x*m) for x in coeff]
    def value(i,j):
        # Physical arguments t=n*i/r, y=j*t. D is the common
        # denominator of g(y), g(t), and s, including at polynomial nodes
        # outside the physical domain where the original expression has poles.
        N=r-i*(j+d-1)
        W=r-2*n*i
        Y=r-2*n*i*j
        J=(n-1)*r
        D=d*N*Y*W
        L=J*N*(1-i*j)*W
        G=J*N*(1-i)*Y
        S=J*i*(j*(1-i*j)*W+(d-1)*(1-i)*Y)
        E=n*r*S*G+n*i*j*(L+S)*(L-G)
        pos=(L+S)**2
        neg=(L-S)**2
        first=a*D**2+c*E+h*pos+p*neg
        second=2*n*r*pos+12*E+3*n*r*neg
        return 4*first*second-30*m*n*r*pos*neg
    return tuple(tuple(value(i,j) for j in range(9)) for i in range(13))


def audit(path):
    A=lagrange(12)
    B=lagrange(8)
    leaves=depth=0
    seen=set()
    with Path(path).open(encoding='ascii') as f:
        rows=reader(f)
        assert next(rows)==['d','n','h']
        for line in rows:
            d,n,h=map(int,line)
            assert h==0 and (d,n) not in seen
            seen.add((d,n))
            raw=points(d,n)
            table=lift(B,tuple(zip(*lift(A,raw))))
            num,h=certify(table)
            leaves+=num
            depth=max(depth,h)
    print('PASS integer Lagrange and two reciprocal charts',len(seen),
          'cells',leaves,'leaves','max depth',depth)
    for lo,hi in ((32,200),(201,512),(513,999)):
        row=[d for d,n in seen if lo<=d<=hi]
        print(lo,hi,'cells',len(row),'dimensions',len(set(row)))


if __name__=='__main__':
    import sys
    if not __debug__:
        raise RuntimeError('Do not use -O')
    audit(sys.argv[1] if len(sys.argv)>1 else 'universal_geom_minimum1.csv')
