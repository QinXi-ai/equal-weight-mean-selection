"""One-budget water filling with a strengthened high-label split. Exact replay."""
import gzip, sys
from fractions import Fraction as F
from certificate import exact_pair, path
from preceding import check_branch
import rows

# (d,n) -> branch, cap times 10000, denominator, tangent numerators
TABLE={
 (13,11):(2,4394,1000,[253,278,296]),
 (14,11):(2,4356,1000,[246,262,296]),
 (14,12):(2,4356,1000,[246,264,294]),
 (15,11):(2,4327,1000,[237,248,297]),
 (15,12):(2,4325,1000,[239,248,292]),
 (15,13):(2,4324,1000,[239,249,289]),
 (16,12):(3,4298,1000,[229,239,288,291,311]),
 (16,13):(2,4297,1000,[225,235,285,296]),
 (16,14):(2,4295,1000,[225,234,269,295]),
 (17,12):(3,4254,1000,[229,274,276,285]),
 (17,13):(3,4255,1000,[212,275,278,291]),
 (17,14):(3,4256,10000,[2278,2775,2877]),
 (18,13):(3,4216,1000,[228,264,276]),
 (18,14):(3,4216,1000,[227,264,275]),
 (18,15):(3,4216,1000,[194,262,266,275]),
 (19,13):(3,4183,1000,[232,252,271]),
 (19,14):(3,4182,1000,[231,253,270]),
 (19,15):(3,4181,1000,[230,254,269]),
 (19,16):(3,4180,1000,[228,254,268]),
 (20,14):(3,4153,10000,[2271,2425,2654]),
 (20,15):(3,4151,1000,[227,243,266]),
 (20,16):(3,4149,10000,[2270,2445,2634]),
 (20,17):(3,4148,1000,[227,245,263]),
 (21,15):(3,4125,10000,[2225,2330,2641]),
 (21,16):(3,4122,10000,[2225,2341,2622]),
 (21,17):(3,4120,10000,[2225,2347,2604]),
 (21,18):(3,4118,1000,[222,235,259]),
 (22,15):(3,4103,1000,[216,225,264]),
 (22,16):(3,4099,10000,[2159,2244,2603]),
 (22,17):(3,4096,10000,[2166,2251,2594]),
 (22,18):(3,4093,10000,[2175,2257,2581]),
 (22,19):(3,4091,1000,[218,226,258])
}
def high_split(d,n,b,cap):
    assert 2*n>d+1 and F(n,2*n-1)<b<1
    u=1-b/n
    eta=1-b
    theta=eta/u
    kap=u-2*eta
    assert theta<cap<F(1,2)
    hmax=((1-rows.floor_sqrt(1-2*cap))/2)**2
    assert n*(u*cap-eta)>=(d-1)*kap*hmax
    marks=[]
    for k in range(d):
        H=d+1-k
        A=n-k*theta
        if A>=(2*n-2)*theta:
            marks.append('H')
        elif 2*b*A>=H and 4*b*(n-1)*A>=n*(n+H-2):
            marks.append('P')
        else:
            raise ValueError(('split',d,n,k,A,H,theta))
    return ''.join(marks)
def params(d,n):
    j,cap,den,grid=TABLE[d,n]
    lower,upper=check_branch(d,n,j)
    b=F(int(1000000*lower),1000000)
    assert b<=lower
    kap=2*b-1-b/n
    g=(F(0),)+tuple(F(x,den)for x in grid)+(F(cap,10000),)
    assert all(a<c for a,c in zip(g,g[1:]))
    inner=rows.central(d,j,(lower,upper))
    l,h=inner
    assert 0<l<h<g[-1]
    assert F(j*(d-j),d*(d-1))/lower<=l<h<=F((j+1)*(d-j-1),d*(d-1))/upper
    report=high_split(d,n,b,g[-1])
    return f'fill{d}_n{n}',b,kap,g,inner,report

def systems(d,n):
    key,b,k,g,inner,report=params(d,n)
    for prof in rows.profiles(d,g,inner):
        A,s,z=rows.forms(prof,n)
        yield A,rows.rhs(s,z,b,k)

def replay(d,n):
    if not __debug__:raise RuntimeError('Run without -O')
    key,b,k,g,inner,report=params(d,n)
    total=hits=0
    with gzip.open(path(key),'rt',encoding='ascii')as f:
        for A,Y in systems(d,n):
            hits+=exact_pair(A,Y,len(A[0]),f)
            total+=1
        assert not f.read()
    print('PASS',key,'laws',total,'atoms',hits,'split',report,flush=True)
    return total

def build(d,n):
    from resume import write
    from generate import solve
    key,b,k,g,inner,report=params(d,n)
    print('begin',key,'split',report,flush=True)
    def gen(seq):
        for prof in rows.profiles(d,g,inner):
            line=next(seq,None)
            if not line:
                A,s,z=rows.forms(prof,n)
                line=solve(A,rows.rhs(s,z,b,k),len(A[0]))
                if not line:raise ArithmeticError((key,prof))
            yield line
    return write(key,gen,lambda:replay(d,n))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    f={'build':build,'check':replay,'parameters':lambda d,n:print(d,n,params(d,n)[-1])}[sys.argv[1]]
    ds=list(map(int,sys.argv[2:]))
    for d,n in sorted(TABLE):
        if not ds or d in ds:f(d,n)
