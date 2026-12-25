"""Rational exchange and affine slack checks at adjacent-layer extremizers."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from collections import defaultdict


def candidate(d, n, p):
    h = d - 2 * p + 1
    rad = p*h*(4*n*(d-p)*(n-p)+p*h)
    r = isqrt(rad)
    if r*r != rad:
        return None
    b = F(p*(2*n*(d-p)-h)-r, 2*n*d*(p-1))
    if not F(n,2*n-1) < b < 1:
        return None
    t = p/(d*b+p)
    kappa = 2*b-1-b/n
    m = b*t+kappa*t*t/(1-2*t)
    if not p-F(1,2) < d*t < n or not p-1 < d*m < p:
        return None
    return b,t,m


def partition(atoms, goal_x, goal_y):
    def greedy(reverse):
        q = {}
        left = goal_x
        for k,l in sorted(atoms, key=lambda v:F(v[1],v[0]) if v[0] else 10**9,
                          reverse=reverse):
            u = atoms[k,l]
            if not k:
                q[k,l] = int(reverse)
            else:
                q[k,l] = min(1,left/(u*k))
                left -= u*k*q[k,l]
        assert left == 0
        return q, sum(atoms[k,l]*l*q[k,l] for k,l in atoms)
    q1,v1 = greedy(False)
    q2,v2 = greedy(True)
    assert v1 <= goal_y <= v2
    r = (goal_y-v1)/(v2-v1) if v2 != v1 else F(0)
    return {v:1-2*((1-r)*q1[v]+r*q2[v]) for v in atoms}


def pair_check(b,n,x,y,atoms):
    def avg(f):
        return sum(p*f(i,j) for (i,j),p in atoms.items())
    u,v = avg(lambda i,j:i),avg(lambda i,j:j)
    e = u-b*x
    h = avg(lambda i,j:i*(i-1))
    assert h == (2*b-1-b/n)*x*x-(1-2*x)*e
    q = partition(atoms,(u+b*x)/2,(v-b*y)/2)
    assert all(abs(val) <= 1 for val in q.values())
    assert avg(lambda i,j:q[i,j]*i) == -b*x
    assert avg(lambda i,j:q[i,j]*j) == b*y
    z = b-avg(lambda i,j:q[i,j])
    assert z >= 2*b*x+e-h-(1-b)
    a = lambda i,j:i/x-j/y
    c = lambda i,j:i+j-x-y
    assert avg(lambda i,j:a(i,j)*c(i,j)) == 0
    assert avg(lambda i,j:a(i,j)**2) == b*(1/x+1/y)
    assert avg(lambda i,j:c(i,j)**2) == b*(x+y)*(1-(x+y)/n)
    assert avg(lambda i,j:a(i,j)*q[i,j]) == -2*b
    assert avg(lambda i,j:c(i,j)*q[i,j]) == (x+y)*z-2*b*x
    assert (z-2*b*x/(x+y))**2 <= b*(1/(x+y)-F(1,n))*(1-4*b*x*y/(x+y))
    q = {a:(val if a[0] else F(1)) for a,val in q.items()}
    signed = {(i,j,sign):p*(1+sign*q[i,j])/2 for (i,j),p in atoms.items()
              for sign in (-1,1) if 1+sign*q[i,j] > 0}
    moment = lambda f:sum(p*f(*a) for a,p in signed.items())
    res = lambda i,j,sign:i-(1-sign)//2
    assert all(res(*a) >= 0 for a in signed)
    assert moment(lambda i,j,sign:res(i,j,sign)*(res(i,j,sign)+1)) == e+h
    assert moment(lambda i,j,sign:sign*i) == -b*x
    assert moment(lambda i,j,sign:sign*j) >= b*y
    m = x+y
    beta = b/n
    lam = (1-beta)*x-(1-b)
    mass = e+h
    assert mass == (2*b-1-beta)*x*x+2*x*e
    samples = 0
    if x < F(1,2):
        for t in (F(1,2),F(1),F(3,2),F(7,4),F(2),F(23,7),m/(4*x),
                  (m//1+F(3,2)-m)/(1-2*x)):
            if not 0 < t < m/(2*x):
                continue
            dist = lambda z:abs(z-round(z))
            first = dist(m+t*(1-2*x))**2
            rlo = first if (2*t).denominator == 1 else (1-mass/2)*first
            lattice = moment(lambda i,j,sign:dist(m+t*(1-2*x+2*res(i,j,sign)))**2)
            actual = moment(lambda i,j,sign:(i+j-m-t*(sign+2*(i-x)))**2)
            upper = b*m*(1-m/n)-2*t*m*lam+t*t*(1-2*x)**2-2*t*(1-x)*(m/x-2*t)*mass
            assert rlo <= lattice <= actual <= upper
            samples += 1
    return int(h > 0),samples


def check(d,n,p,b,t,m):
    j = p-1
    h = (1-2*t)/(2*d*t-2*j-1)
    r2 = d*(1+h)**2/(4*(1+d*h))
    delta = (1+h)/(2*r2)
    sep = 1/r2
    mass = (n-d*t,t,t)
    mu = (n-d*m,m,m)
    w = (1,1,d-1)
    u = (d*t*delta/n,(mass[0]*delta+(d-1)*t*sep)/n)
    beta,eta = b/n,1-b
    gamma = beta+eta
    frac = 1-F(1,n)
    var = (mass[0]*u[0]+d*t*u[1])/n
    miss = b-sum(q*(s-x)**2/x for q,s,x in zip(w,mu,mass))
    assert miss >= 0
    gmean = [F(0),F(0)]
    eprod = [[F(0)]*2 for _ in w]
    pairs = [defaultdict(F) for _ in range(3)]
    for l,pi in ((j,p-d*m),(p,d*m-j)):
        for i,k in product((0,1),repeat=2):
            a = F(l if i else d-l,d)
            c = F(l-i if k else d-l-1+i,d-1)
            prob = pi*a*c
            if not prob:
                continue
            count = (n-l,i,k)
            for z,(f,g) in enumerate(((i,n-l),(n-l,i),(i,k))):
                pairs[z][f,g] += prob
            dz0 = -(l-d*t)*delta
            dz = lambda h1:dz0+((h1-t)+h*(l-d*t))/r2
            dm = dz0+t*(l-d*t)*(1+d*h)/(n*r2)
            norm = (l*(1-2*t)+d*t*t+h*(l-d*t)**2)/r2
            assert norm == b*n*var
            for r in (0,1):
                target = dz(i) if r else dz0
                # Average over all possible one-count removals from this atom.
                if r:
                    source = ((n-l,delta,dz0),(l-i,sep,dz(1)))
                else:
                    source = ((l,delta,dz(1)),)
                val = sum(a1*(gap-src+target) for a1,gap,src in source)/n
                assert val >= 0
                assert val == u[r]-b*var+frac*target-dm
                gmean[r] += prob*val
                for s in range(3):
                    eprod[s][r] += prob*count[s]*val
    for r in (0,1):
        assert gmean[r] == gamma*u[r]-beta
        row = []
        for s in range(3):
            gap = 0 if s == r else (sep if r and s else delta)
            a = eprod[s][r]/(b*mass[s])
            assert a >= 0
            assert a == mu[s]/(b*mass[s])*(u[r]-b*var)+u[min(s,1)]-F(1,n)-frac*gap
            row.append(a)
        assert sum(q*((1+beta)*x-y)*z for q,x,y,z in zip(w,mass,mu,row)) == (u[r]-b*var)*miss/b
    repeats = 0
    samples = 0
    for a1,(s,r) in zip(pairs,((1,0),(0,1),(1,2))):
        rr,ss = pair_check(b,n,mass[s],mass[r],a1)
        repeats += rr
        samples += ss
    return repeats, int(u[0]<b*var<u[1]), samples


def main():
    examples = set()
    for d in range(4,81):
        for n in range(4,60):
            for p in range(2,min(d//2,n)+1):
                if candidate(d,n,p):
                    examples.add((d,n,p))
    selected = sorted(examples)
    if len(selected) > 160:
        selected = selected[::len(selected)//160+1]
    rep,flip,samples = 0,0,0
    for d,n,p in selected:
        r,f,ss = check(d,n,p,*candidate(d,n,p))
        rep += r
        flip += f
        samples += ss
    print("adjacent rational examples",len(selected),"of",len(examples))
    print("opposite signs of u-Bv",flip)
    print("ordered pairs",len(selected)*3,"with repeated tested coordinate",rep)
    print("integer strengthened tests",samples)
    print("PASS")


if __name__ == "__main__":
    main()
