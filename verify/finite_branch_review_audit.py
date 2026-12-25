"""Exact direct coefficient expansions and pointwise branch checks.

No interpolation, external packages, numerical root finding or law files.
Run python -B finite_branch_review_audit.py [--grid MAX_D MAX_N].
"""
from collections import Counter, defaultdict
from math import isqrt
import argparse
import finite_branch_review as lookup
import envelope_exact as original


class Poly(dict):
    """Sparse integer polynomials in at most four formal variables."""
    def __init__(self, v=0):
        if type(v) is int:
            super().__init__({(0,0,0,0):v} if v else {})
        else:
            super().__init__(v)

    @classmethod
    def var(cls, i):
        return cls({tuple(int(i == j) for j in range(4)):1})

    def __add__(self, v):
        out = Poly(self)
        for k,y in Poly(v).items():
            z = out.get(k,0)+y
            if z:
                out[k] = z
            else:
                out.pop(k,None)
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly({k:-q for k,q in self.items()})

    def __sub__(self, v):
        return self+(-v)

    def __rsub__(self, v):
        return -self+v

    def __mul__(self, v):
        out = defaultdict(int)
        v = Poly(v)
        for (a,b,c,d),q in self.items():
            for (i,j,k,l),r in v.items():
                out[a+i,b+j,c+k,d+l] += q*r
        return Poly({k:q for k,q in out.items() if q})

    __rmul__ = __mul__

    def __pow__(self, k):
        assert type(k) is int and k >= 0
        p = Poly(1)
        for _ in range(k):
            p *= self
        return p


def branch(d,n,p,X):
    return n*(p-1)*X*X-p*(2*n*(d-p)-(d-2*p+1))*X+n*p*(d-p)*(d-p+1)


def cubic(d,n,p):
    """R as a cubic in d, independent of the production coefficient order."""
    return (n*n*(d**3+d*d*(-7*p-2)+d*(-4*p**3+15*p*p+12*p+1)
                 +8*p**4-5*p**3-14*p*p-5*p)
            +2*n*p*(p+1)*(d*d+d*(2*p*p-5*p-2)-4*p**3+2*p*p+5*p+1)
            +2*p*p*(p+1)*(d+2*p*p-2*p-1))


def identities():
    d,n,p,X = [Poly.var(i) for i in range(4)]
    F = branch(d,n,p,X)
    G = branch(d,n,p+1,X)
    assert p*G-(p+1)*F == 2*(n*(p-d)+(n-1)*X)*p*(p+1)+n*X**2
    assert (n*(d*n)**2-2*(2*n*(d-2)-d+3)*d*n*(2*n-1)
            +2*n*(d-2)*(d-1)*(2*n-1)**2 == n*(n*(d-4)+2)**2)
    assert branch(d,n,p,d-p+1) == (p-n)*(d-2*p+1)*(d-p+1)
    r = d
    assert branch(r+p+X-1,n,p,X) == -(n-p)*X*X+p*(r+n-p)*X+n*p*r*(r-1)
    z = n-p
    assert (4*(p*p+4*z*n*p)*(p*p*z*z)-(2*z*p*p-4*z*n*p)**2
            == 16*z**3*n*(p-1)*p*p)
    assert (n*p*p*(z+1)**2-2*p*(p-1)*(n*z*z+p*(z+1)*z)
            == -p*(p*((3*p-6)*z*z-p-3*z)+(p-2)*z**3))
    assert 4*branch(2*d,n,p,d) == n*(p-1)*(2*d-2*p)**2+4*p*(2*d-2*p+1)*d
    assert branch(d,n,p,d+1-n) == (p-n)*((d+1-n-p)**2-(n-1)*p*(n-p))
    assert branch(d,n,p,d-p) == (d-p)*(n*(2*p-d)+p*(d-2*p+1))
    a,b,c = n*(p-1),-p*(2*n*(d-p)-(d-2*p+1)),n*p*(d-p)*(d-p+1)
    A,B,C = n*p,-(p+1)*(2*n*(d-p-1)-(d-2*p-1)),n*(p+1)*(d-p-1)*(d-p)
    assert (a*C-A*c)**2-(a*B-A*b)*(b*C-B*c) == n*n*(d-p)*cubic(d,n,p)
    assert cubic(d,n,p) == original.evaluate(original.coefficients(d,n),p)
    assert cubic(3*p,n,p) == 2*p*(p+1-n)*(n*(2*p**3-2*p*p-2*p+1)+2*p**3+p*p-p)
    assert cubic(3*p+X,n,p) == (
        cubic(3*p,n,p) + X*(cubic(3*p+1,n,p)-cubic(3*p,n,p)
                             -2*n*(p*p+(n+1)*p-n)-n*n)
        + X*X*2*n*(p*p+(n+1)*p-n) + X**3*n*n)
    x,y,t = d,n,p
    a = 2*x*x+y-1
    U = a+x+x*y
    # Eliminate 1/n from the branch pair at d=2x+y.
    W = (x*(y+1)*branch(2*x+y,1,x+1,X)
         -(x+1)*(y-1)*branch(2*x+y,1,x,X))
    assert W == a*X*X-2*x*U*X+2*x*x*(x+1)*(x+y)
    assert U*U-2*a*(x+1)*(x+y) == (x*x-1)*(y*y-1)
    h = 2*x*t-y
    m = U+x*y-t
    assert ((x+h+1+t)*(2*(x+1)*(x+y)*a-(a+x)*m)-2*(x+1)*a*t*(t+1)
            == (x-y+1)*(t*t-2*t*x*y+x*x+y*y-1))
    i = 2*t*t-1
    dim = 2*i+4*t**3-3*t
    assert branch(dim,2*i,y,2*t*i) == 2*i*(y-i)*(y-i-1)*(y-2*i)
    # Smaller-root derivative at both tied branches, expanded for t>=2.
    for j in (i,i+1):
        derivative = 2*(2*i)*(j-1)*(2*t*i)-j*(4*i*(dim-j)-(dim-2*j+1))
        shifted = sum(val*(t+2)**idx[2] for idx,val in derivative.items())
        assert all(v < 0 for v in shifted.values()) and (0,0,0,0) in shifted
    print('PASS direct polynomial identities, branch cubic, adjacent ties and signs')


def quartic_signs():
    """Verify the two strict signs by direct expansion over the positive cone."""
    a,b,c,_ = [Poly.var(i) for i in range(4)]
    terms = cubic(a,b,c)
    assert all(d <= 3 and n <= 2 and p <= 5 and d+n+p <= 6
               for (d,n,p,_) in terms)
    # u=(a+4)/4, s=18*b/(25*(1+b)), k=(u^2+1/8)/(1-s).
    w = a+4
    C = 18*b
    S = 25*(1+b)
    K = w*w+2
    D = 32*(S-C)
    N = 2*K*S*S
    # d=M/D, n=N/(DC), p=P/D.
    for off,shift in ((0,0),(1,0),(1,1)):
        M = K*((w+5)*S-2*C)-(1+shift)*D
        P = 2*K*S-off*D
        R = sum(v*M**d*N**n*P**p*D**(6-d-n-p)*C**(2-n)
                for (d,n,p,_),v in terms.items())
        assert R and all((v > 0) == bool(off) for v in R.values())
        assert (0,0,0,0) in R and (0,8,0,0) in R
        assert max(idx[1] for idx in R) == 8
        print('PASS quartic bound',off,'shift',shift,'terms',len(R),'sign',1 if off else -1,
              'constant',R[0,0,0,0],'leading edge',R[0,8,0,0])


def staircase_signs():
    """Last branch at T_n-1. All symbolic checks here are direct expansions."""
    x,y = Poly.var(0),Poly.var(1)

    def exact_div(poly,k):
        assert all(z%k == 0 for z in poly.values())
        return Poly({m:z//k for m,z in poly.items()})

    def strict(poly,sgn):
        assert (0,0,0,0) in poly and all(sgn*z > 0 for z in poly.values())
        return len(poly)

    # v >= 1, a >= 5. At the real onset minus one use 2R=A+B*sqrt(Q).
    v = 1+2*x
    n = v*v+5+2*y
    p = exact_div(n+v+1,2)
    q = p-1
    Q = (n-1)*p*(n-p)
    d = n-2+p
    base = cubic(d,n,q)
    up,down = cubic(d+1,n,q),cubic(d-1,n,q)
    A = 2*base+(up+down-2*base)*Q
    B = up-down+2*n*n*(Q-1)
    print('PASS staircase a>=5 terms',strict(A,1),strict(A*A-Q*B*B,1))
    # Integer-part issue at a=1,3.
    for a,start in ((1,2),(3,7)):
        z = start+x
        m = 2*z**3+(3*a-2)*z-2
        if a == 1:
            strict(2*m-1-(z-2)**2,1)
        else:
            strict(2*m+1-(23*z*z+12*z+60),1)
        for i in range(start,start+4):
            v = i+4*x
            n = v*v+a
            p = exact_div(n+v+1,2)
            q = p-1
            Q = (n-1)*p*(n-p)
            M = 2*v**3+(3*a-2)*v-2
            assert 16*Q-M*M == (3*a*a-4)*v*v+4*a*v+4*a**3-4*a*a-4*a
            H = M[0,0,0,0]
            delta = (H-1)%4+1 if a == 1 else H%4
            dim = n-1+p+exact_div(M-delta,4)
            R = cubic(dim,n,q)
            sign = 1 if (i%4 == 1) == (a == 1) else -1
            count = strict(R,sign)
            print('PASS staircase a',a,'v0',i,'delta',delta,'sign',sign,'terms',count)
    for v in range(7):
        n = v*v+3
        T,p,_ = lookup.onset(n)
        assert lookup.winners(T-1,n) == (p-int(v == 4),)
    for n,expected in ((3,(2,2)),(4,(2,2,2,2,3)),(5,(2,2,2,2,2,3,3,3))):
        T,_,_ = lookup.onset(n)
        assert [lookup.winners(d,n) for d in range(4,T)] == [(j,) for j in expected]
    print('PASS staircase small cases')


def staircase_checks(limit=216):
    cells = 0
    for n in range(3,limit+1):
        T,p,_ = lookup.onset(n)
        last = lookup.last_winner(n)
        assert lookup.winners(T-1,n) == (last,) and last in (p-1,p)
        prev = 3
        for j in range(2,last+1):
            d = lookup.staircase_representative(n,j)
            assert prev < d < T and lookup.winners(d,n) == (j,)
            assert lookup.quartic_winners(d,n) == (j,)
            prev = d
            cells += 1
    print('PASS staircase unique witnesses through n',limit,'witnesses',cells)


def direct(d,n,selected,stats):
    """Check every competing original quadratic at the proposed root."""
    if n == 1 or d < 4:
        assert selected == ((0,) if n == 1 else (1,))
        return
    j = selected[0]
    assert 2 <= j <= min(n,d//2)
    a = n*(j-1)
    b = j*(2*n*(d-j)-(d-2*j+1))
    c = n*j*(d-j)*(d-j+1)
    x = b,b*b-4*a*c,2*a
    assert x[1] > 0
    found = []
    for i in range(1,min(n,d//2)+1):
        # Sign of A X - B via strict comparison with the isolated root.
        def sign(A,B):
            if A == 0:
                return (B<0)-(B>0)
            t = A*b-2*a*B
            if A < 0:
                t = -t
            if t < 0:
                res = -1
            else:
                z = t*t-A*A*x[1]
                res = (z>0)-(z<0)
            return -res if A < 0 else res
        g = n*(i-1)
        h = i*(2*n*(d-i)-(d-2*i+1))
        r = n*i*(d-i)*(d-i+1)
        if sign(2*g,h) >= 0:
            # To the right of the vertex X already exceeds the smaller root.
            continue
        # a F_i(X) = (g b - h a) X + r a - g c.
        value = sign(g*b-h*a,g*c-r*a)
        assert value <= 0,(d,n,i,j)
        if value == 0:
            found.append(i)
    assert tuple(found) == selected,(d,n,selected,found)
    stats.update(branches=min(n,d//2))


def cell(d,n,stats):
    test = lookup.winners(d,n)
    assert lookup.quartic_winners(d,n) == test,(d,n,test)
    assert original.solve(d,n).winners == test,(d,n,test)
    direct(d,n,test,stats)
    stats.update(cells=1)
    if len(test) > 1:
        i,j = test
        if j == n:
            T,p,tied = lookup.onset(n)
            assert (d,i,tied) == (T,p,True)
            stats.update(simplex_ties=1)
        else:
            t = isqrt((i+1)//2)
            assert lookup.adjacent_family(t) == (d,n,i) and j == i+1
            stats.update(interior_ties=1)


def onset(n):
    vals = []
    for j in range(2,n):
        q = (n-1)*j*(n-j)
        v = isqrt(q)
        vals.append((n+j-1+v+int(v*v<q),j,v*v==q))
    T,i,tie = lookup.onset(n)
    assert T == max(r[0] for r in vals)
    exact = [(t,j,q) for t,j,q in vals if q and t == T]
    assert exact == ([(T,i,True)] if tie else [])
    assert original.onset(n) == (T,i)


def exceptional():
    stats = Counter()
    for n in range(3,120):
        onset(n)
        T,_,_ = lookup.onset(n)
        for d in range(4,T):
            cell(d,n,stats)
    print('PASS pre-onset finite range 3 <= n < 120',dict(stats),flush=True)


def grid(maxd,maxn):
    stats = Counter()
    for n in range(1,maxn+1):
        if n >= 3:
            onset(n)
        for d in range(1,maxd+1):
            cell(d,n,stats)
    print('PASS grid',maxd,maxn,dict(stats),flush=True)


def large():
    count = 0
    for t in list(range(2,101))+[10**i+7 for i in (12,48,120,256)]:
        d,n,p = lookup.adjacent_family(t)
        for m,expect in ((d-1,(p,)),(d,(p,p+1)),(d+1,(p+1,))):
            assert lookup.winners(m,n) == lookup.quartic_winners(m,n) == expect
            assert original.solve(m,n).winners == expect
            count += 1
        T,k,tied = lookup.onset(t*t)
        assert tied and k == t*(t+1)//2 and T == (t**3+3*t*t)//2-1
        assert lookup.winners(T,t*t) == (k,t*t)
        count += 1
    assert original.solve(775,110).winners == (110,)
    x = lookup.root(775,110,99)
    a,q,c = x
    assert isqrt(q)**2 == q
    u = a-isqrt(q)
    for j in (99,100):
        assert (110*(j-1)*u*u-j*(220*(775-j)-(775-2*j+1))*u*c
                +110*j*(775-j)*(776-j)*c*c) == 0
        assert 220*(j-1)*u < j*(220*(775-j)-(775-2*j+1))*c
    print('PASS large ties and their neighbors',count,'and nonglobal tie at 775/110')


def main():
    if not __debug__:
        raise RuntimeError('Assertions required')
    parser = argparse.ArgumentParser()
    parser.add_argument('--grid',type=int,nargs=2,metavar=('MAX_D','MAX_N'))
    opt = parser.parse_args()
    identities()
    quartic_signs()
    staircase_signs()
    staircase_checks()
    exceptional()
    large()
    if opt.grid:
        grid(*opt.grid)


if __name__ == '__main__':
    main()
