"""Independent exact checks for the two integer projection lemmas.

Uses the original branch quadratics, a quartic Bernstein test, and direct
computations from the projections. No certificate files or numerical packages.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, gcd
from random import Random

HALF=F(1,2)
QUARTER=F(1,4)


def bernstein(poly,l,h):
    """Power coefficients in increasing order on the original axis."""
    n=len(poly)-1
    a=[sum(comb(k,j)*l**(k-j)*poly[k] for k in range(j,n+1))*(h-l)**j
       for j in range(n+1)]
    return tuple(sum(a[j]*F(comb(i,j),comb(n,j)) for j in range(i+1))
                 for i in range(n+1))


def constants():
    C=(9,-29,4,48)
    D=(1077,-3934,1317,5500,-1320)
    for i in range(8):
        t=F(i,16)
        K=t*(1-2*t)*(t+F(1,3))/(1-t)
        gamma=F(11,20)
        assert sum(x*t**k for k,x in enumerate(C))==24*(1-t)*((1-t)/2-K-F(1,8))
        assert sum(x*t**k for k,x in enumerate(D))==1200*(4-t)*(1-t)*(
             gamma*((1-t)*(1-gamma/4)/(1-t/4)-K)-QUARTER)
    mins=[min(min(bernstein(c,F(i,8),F(i+1,8))) for i in range(4))for c in (C,D)]
    assert mins==[F(47,48),F(1409,128)]
    assert gamma*(F(5,6)*(1-gamma/4)-F(5,24))>=QUARTER
    # Low lemma (8). For a>=3, both the constant and linear terms
    # are bounded from below by the values used here.
    for a,y,b in [(3,F(2,3),F(1,3)),(2,HALF,F(531,1000)),(2,F(8,15),HALF)]:
        assert y/2-a*(1-y)+a*b*F(707,1000)>0
        assert -QUARTER+(1-y)*a*(a+1)-a*b*F(2207,1000)>0
    assert (F(59,60)+F(1,24))**2<4*F(1,3)*(1-F(1,40))
    # In (5) of the high lemma the discrepancy at 1, derivative and
    # quadratic coefficient determine the polynomial.
    for k in (HALF,3*HALF,5*HALF,7*HALF):
        for S in (F(7,10),F(7,6),F(9,4),F(13,2)):
            for z in range(4):
                f=z*((2*k*S-HALF)*(3-z)/2-k*k+QUARTER)
                assert S*S-QUARTER-f==(S-k)**2-k*(S-k)*(z-1)+(k*S-QUARTER)*(z-1)**2
    print('PASS short intervals and scalar coefficients, Bernstein minima',*mins,flush=True)


@lru_cache(None)
def branch(d,i,q):
    """Bisection BELOW the smaller zero, with the integer polynomial."""
    assert 2<=i<=d//2 and 0<=i*q<=1
    z=d-2*i+1
    m,n=q.numerator,q.denominator
    scale=2**34
    # i*d*z*(2b-1-qb) - (i-1)*(db-i)^2
    lim=i*(2*n*(d-i)-m*z)
    den=2*n*d*(i-1)
    def negative(h):
        return i*d*z*((2*n-m)*h-n*scale)*scale < (i-1)*n*(d*h-i*scale)**2
    lo=0
    hi=min(scale+1,lim*scale//den+1)
    while lo+1<hi:
        x=(lo+hi)//2
        if negative(x):lo=x
        else:hi=x
    assert negative(lo) and den*lo<=lim*scale
    return F(lo,scale)


def test_variance(d,M,b,q):
    """All A>=M at once if possible. g is evaluated at the worst pair."""
    u=1-b*q
    t=d*(1-b)/u
    if t<=M:return True
    if 2*b<=1+b*q:return False
    # (b*A*(1-q*A)-1/4)*(d-2*A)^2 - A^2*(d*(1-b)-u*A)^2
    h=d*(1-b)
    C=(-QUARTER*d*d,b*d*d+d,-b*q*d*d-4*d*b-1-h*h,
       4*b+4*b*q*d+2*h*u,-4*b*q-u*u)
    if min(bernstein(C,M,t))>=0:return True
    # At small A we can replace A*g by A-M. Use concavity up to a
    # rational junction found by direct evaluation of the two polynomials.
    def left(x):
        return b*x*(1-q*x)-(x-M)**2>=QUARTER
    if not left(M):return False
    if left(t):return True
    lo,hi=M,t
    for _ in range(10):
        mid=(lo+hi)/2
        if left(mid):lo=mid
        else:hi=mid
    return min(bernstein(C,lo,t))>=0


def second_guard():
    """Integer n cut into a short initial list followed by one unbounded tail."""
    count=early=tests=explicit=last=0
    for d in range(5,1344):
        P=[p for p in range(3,d//2+2)if d<5*p-4]
        count+=len(P)
        if not P:continue
        # Any branch at q=0 legal at p=min(P) is legal thereafter.
        i0=2
        while i0<min(d//2,min(P)) and 125*(2*i0+1)**3<216*d*d:
            i0+=1
        b=branch(d,i0,F(0))
        for k,p in enumerate(P):
            M=F(2*p-3,2)
            n=max(p,4)
            if d*(1-b)<=M*(1-b/n):
                early+=len(P)-k
                break
            def check(q,r):
                bb=max(branch(d,i,q) for i in range(2,min(d//2,p)+1))
                if 2*p<=d:
                    bb=max(bb,F(p,2*d*(p-1))*(2*(d-p)-(d-2*p+1)*r))
                return bb>=1 or test_variance(d,M,bb,r)
            tests+=1
            while not check(F(0),F(1,n)):
                assert check(F(1,n),F(1,n)),(d,p,n)
                explicit+=1
                n+=1
                assert n<=max(2000,p+100)
            last=max(last,n)
    assert count==271213 and count==early+tests
    print('PASS independent lower branch bisection + quartic guard',count,'pairs',
          early,'range exclusions',tests,'tails',explicit,'individual budgets',
          'largest tail start',last,flush=True)


def four_cube():
    """Dual test by minors rather than reducing univariate projection lists."""
    from itertools import combinations
    X=list(product((0,1),repeat=4))
    def character(x,m):
        return (-1)**sum(v*k for v,k in zip(x,m))
    M=[tuple(character(x,m)for m in X if sum(m)>=3)for x in X]
    @lru_cache(None)
    def det(rows):
        if not rows:return 1
        return sum((-1)**i*M[row][len(rows)-1]*det(rows[:i]+rows[i+1:])
                   for i,row in enumerate(rows))
    rays=set()
    for I in combinations(range(16),6):
        v=[0]*16
        for j,i in enumerate(I):v[i]=(-1)**j*det(I[:j]+I[j+1:])
        if max(v)>0 and min(v)<0:continue
        c=gcd(*v)
        if not c:continue
        if min(v)<0:c=-c
        rays.add(tuple(q//c for q in v))
    assert len(rays)==56
    for w in product((-1,0,1),repeat=4):
        for j in range(-4,5):
            a=[sum(v*u for v,u in zip(w,x))-j for x in X]
            b=[y*y-y for y in a]
            c=gcd(*b)
            if c:rays.discard(tuple(v//c for v in b))
    assert not rays
    print('PASS four-cube by complementary maximal minors',flush=True)


def projections():
    from audit_projections import beta_upper,fracvar
    rng=Random(788913)
    trials=short=0
    for d,n in ((4,4),(5,5),(6,10),(8,4),(9,4),(11,13),(12,5),(18,67),
                (23,8),(26,9),(27,9),(48,7),(61,10),(112,135),(200,4)):
        b=beta_upper(d,n)
        u=1-b/n
        t=(1-b)/u
        for i in range(7):
            x=[t*(1-F(rng.randint(0,i),10))for _ in range(d-1)]
            X=n-sum(x)-2*t
            if not X:continue
            h=[v*(1-b-u*v)/(1-2*v)for v in x]
            H=sum(h)
            Y=X+H
            assert H*(1-2*t)<=(1-b)*X
            for _ in range(8 if d<50 else 2):
                L=rng.randrange(1,5)
                w=[rng.randrange(-2,L+3)for _ in x]
                if rng.randrange(3)==0:w=[rng.randrange(2)for _ in x]
                R=sum(v*z for v,z in zip(w,x))
                W=sum(v*v*z for v,z in zip(w,x))
                Q=sum(v*z for v,z in zip(w,h))
                J=b*(W-R*R/n)-Q*Q
                assert J>=b*R*(1-sum(x)/n)-Q*H
                assert J>=2*b*t*W/n
                v0=J+L*L*t*(1-t)-2*b*t*L*R/n
                g0=(L*b*(1-2*t/n)-2*(b*R/n-H*Q/X))/(1+H/X)
                c=(b*X*X/n+H*H)/Y**2
                is_short=Y<1-2*t or (t<F(1,6) and Y<2)
                if not is_short:assert 4*v0+g0*g0>=1
                for a in (F(0),F(1,29),F(2,5),F(1)):
                    Xw=x+[t+(1-a)*X,t+a*X]
                    Hw=h+[-(1-a)*H,-a*H]
                    coeff=w+[0,L]
                    delta=sum(v*z for v,z in zip(coeff,Xw))
                    loss=sum(v*z for v,z in zip(coeff,Hw))
                    P=delta-loss
                    B=sum(v*v*z for v,z in zip(coeff,Xw))
                    v=b*(B-delta**2/n)-loss**2
                    assert v==v0+g0*a*L*Y-c*(a*L*Y)**2
                    assert P==R-Q+L*(t+a*Y)
                    assert v>=fracvar(P)
                    trials+=1
                    if is_short:
                        K=sum(z*z/y for z,y in zip(Hw,Xw)if y)
                        assert b/2-K>=F(1,8)
                        assert F(11,20)*(b*(1-F(11,20*n))-K)>=QUARTER
                        short+=1
    print('PASS high-transfer rational directions',trials,'including short',short,flush=True)


def tests():
    if not __debug__:raise RuntimeError('Run without -O')
    constants()
    four_cube()
    second_guard()
    projections()


if __name__=='__main__':tests()
