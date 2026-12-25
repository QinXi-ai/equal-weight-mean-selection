"""Exact tests of the two shifted projection laws and the small count coupling."""
from fractions import Fraction as F
from random import Random
from math import isqrt
from collections import Counter, defaultdict
from itertools import combinations
from audit_weighted_cap import law, psd, dot


def laplacian(V):
    return [[int(i==j)*sum(row)-w for j,w in enumerate(row)]
            for i,row in enumerate(V)]


def coupled(a,b):
    # a and b are the vectors of rare event probabilities, in that order.
    n,k = len(a),len(b)
    x,y = sum(a),sum(b)
    assert y<=x and x+y<1 and x>0
    out = defaultdict(F)
    for j,h in combinations(range(k),2):
        for i,p in enumerate(a):
            out[(i,),(j,h)] = b[j]*b[h]*p/x
    for j,q in enumerate(b):
        for i,p in enumerate(a):
            out[(i,),(j,)] = p*q*(1-(y-q)/x)
        out[(),(j,)] = q*(1-x)
    for i,h in combinations(range(n),2):
        out[(i,h),()] = a[i]*a[h]
    for i,p in enumerate(a):
        out[(i,),()] = p-sum(w for (u,v),w in out.items() if i in u)
    out[(),()] = 1-sum(out.values())
    assert min(out.values())>=0 and sum(out.values())==1
    atoms = [(w,u+tuple(j+n for j in v)) for (u,v),w in out.items()]
    for (u,v),w in out.items():
        if w:
            assert abs(len(u)-len(v)-x+y)<=2
    for i,p in enumerate(a+b):
        assert sum(w for w,t in atoms if i in t)==p
        for j in range(i):
            assert sum(w for w,t in atoms if i in t and j in t)==p*(a+b)[j]
    return sum(w>0 for w in out.values())


def shifted(p,c,stat):
    n = len(p)
    I = range(n)
    assert min(c)>0 and max(c)<=1 and c==sorted(c,reverse=True)
    nu = dot(p,c)
    radius = sum(w*min(a,1-a) for w,a in zip(c,p))
    if radius<1:
        return
    # For non-square nu use a rational displacement just below the analytic
    # value. Check the required inequality at that displacement separately.
    q = 10**9
    L = min(radius,F(isqrt((q*q*nu)//1),q)+F(1,4))
    clip = set()
    if L==radius:
        tau = F(1)
    else:
        while True:
            tau = (L-sum(c[i]*(1-p[i]) for i in clip))/sum(
                c[i]*p[i] for i in I if i not in clip)
            new = {i for i in I if tau*p[i]>1-p[i]}
            if new==clip:
                break
            assert clip<new
            clip = new
    d = [min(tau*v,1-v) for v in p]
    assert 0<tau<=1 and dot(c,d)==L and L*tau>=1
    assert 2*(L*tau-1)*(L-1)>=1-tau
    assert L>=1 and (L-F(1,4))**2<=nu
    H = [i for i in I if d[i]==1-p[i]]
    N = [i for i in I if i not in H]
    atoms = []
    W = [[F(0)]*n for i in I]
    for s in (-1,1):
        target = [p[i]+s*d[i] for i in I]
        M,sub = law(target)
        for w,x in sub:
            assert abs(dot(c,x)-nu)<L+1
            atoms.append((w/2,x))
        for i in I:
            for j in I:
                W[i][j] += M[i][j]*c[i]*c[j]/2
    mat = laplacian(W)
    assert all(sum(W[i][j] for i in N)<=c[j]*d[j] for j in H)
    assert all(sum(W[i][j] for j in H)<=(1-tau)*c[i]*p[i]/2 for i in N)
    for J,scale in [(H,d),(N,p)]:
        psd([[int(i==j)*c[i]*scale[i]-mat[i][j] for j in J] for i in J])
    assert all(sum(w*x[i] for w,x in atoms)==p[i] for i in I)
    A = [[int(i==j)*L*c[i]*d[i]-mat[i][j] for j in I] for i in I]
    V = [[sum(w*(x[i]-p[i])*(x[j]-p[j]) for w,x in atoms)*c[i]*c[j]
          for j in I] for i in I]
    direct = laplacian(V)
    assert direct==[[A[i][j]-d[i]*d[j]*c[i]*c[j] for j in I] for i in I]
    psd(A)
    psd(direct)
    stat['projection_pairs']+=1
    stat['projection_atoms']+=len(atoms)
    stat['full_shift']+=int(tau==1)
    stat['nonzero_cross']+=int(any(W[i][j] for i in N for j in H))


def audit():
    assert __debug__
    rng = Random(801445)
    stat = Counter()
    for n in range(2,11):
        for r in range(25):
            v = [F(rng.randrange(1,21),20) for i in range(n)]
            p = [x/(sum(v)+F(1,20)) for x in v]
            a,b = p[:r%(n+1)],p[r%(n+1):]
            if sum(a)<sum(b):
                a,b=b,a
            stat['small_atoms']+=coupled(a,b)
            stat['small_couplings']+=1
            c = sorted([F(rng.randrange(10,21),20) for i in range(n)],reverse=True)
            p = [F(rng.randrange(1,20),20) for i in range(n)]
            if r%3==0:
                p=[F(1,3)]*(n-1)+[F(4,5)]
            shifted(p,c if r%2 else [F(1)]*n,stat)
    # Exercise both blocks when the active support is mostly above 1/2.
    for n in range(7,12):
        shifted([F(5,8)]+[F(1,2)]*(n-1),[F(1)]*n,stat)
    assert stat['nonzero_cross'] and stat['full_shift']
    print('PASS projected tests, raw covariance and rare-count couplings',dict(stat))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    audit()
