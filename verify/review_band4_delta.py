"""Fixed-pair defect bound by exact quartics for the equal profile with H>1."""
from sys import argv
from functools import lru_cache
from anchor_rational import F
from review_band7_geometry import bernstein
from review_band5_integer import polynomial
from review_band5_exact import branch_range
from review_band4_cover import branch


def square(a,b,c):
    return a*a,2*a*b,b*b+2*a*c,2*b*c,c*c


def certify(d,n,delta,depth=36):
    assert 27<=d<216 and 3<=n and 2*n<d and 0<=delta<F(1,4)
    b,t=branch_range(d,n)
    branch(d,n,b,t)
    if b==1-F(n-1,d):
        # A simplex branch may meet a half-integer exactly. Certify that
        # the linear branch is active before collapsing the enclosure.
        branch(d,n,b,b)
        t=b
    c=F(n,d)
    p,D=polynomial(d,n,b)
    # H_eq(b)-1 times the positive (1-2*c*q), with q=T/n.
    test=(F(-1),n*(1-b)+2*c,-n*(1-b/n)*c,F(0),F(0))
    @lru_cache(None)
    def polys(j):
        rows=[]
        for v in (b,t):
            Q=square(-F(j),n*v+2*c*j,-n*c*(1+v/n))
            rows.append(tuple(a+(delta-F(1,4))*u-4*delta*w for a,u,w in zip(p,D,Q)))
        return rows
    todo=[(F(0),F(1),0)]
    length=F(0)
    leaves=excluded=deep=0
    while todo:
        l,h,k=todo.pop()
        q=(l+h)/2
        empty=max(bernstein(test,l,h))<=0
        # A single integer works throughout each leaf. Using a non-nearest
        # integer can only make the claimed lower bound more stringent.
        j=int((F(1,2)+n*q*(b-c*q*(1+b/n))/(1-2*c*q))//1)
        if empty or all(min(bernstein(row,l,h))>=0 for row in polys(j)):
            length+=h-l
            deep=max(deep,k)
            leaves+=1
            excluded+=int(empty)
        elif k<depth:
            todo.extend(((q,h,k+1),(l,q,k+1)))
        else:
            print('FAIL quartic',d,n,delta,l,h,j,flush=True)
            return False
    assert length==1 and 0<=excluded<leaves
    print('PASS quartic',d,n,'delta',delta,'leaves',leaves,'excluded',excluded,'depth',deep,
          'length',length,flush=True)
    return True


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    delta=F(argv[1])
    pairs=[tuple(map(int,p.split(','))) for p in argv[2:]]
    passed=[p for p in pairs if certify(*p,delta)]
    print('completed quartic',len(passed),'of',len(pairs),passed,flush=True)
    if not pairs or len(passed)<len(pairs):raise SystemExit(1)
