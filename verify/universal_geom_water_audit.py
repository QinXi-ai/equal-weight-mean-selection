"""Independent branch, water quartic and dispersion checks. No search imports."""
from collections import Counter
from csv import reader
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from random import Random


def data(fn):
    with Path(fn+'.csv').open(encoding='ascii') as f:
        rows = reader(f)
        next(rows)
        yield from rows


def root_lo(x):
    return F(isqrt((x.numerator << 128)//x.denominator),1 << 64)


def trim(p):
    while p and not p[-1]:
        p.pop()
    return p


def sturm(p,t):
    # Require strict positivity at both ends and no real zero between.
    def signs_at(x):
        signs=[]
        for poly in sequence:
            value=sum(y*x**i for i,y in enumerate(poly))
            if value:
                signs.append(value>0)
        return sum(a!=b for a,b in zip(signs,signs[1:]))
    if p[0]<=0 or sum(y*t**i for i,y in enumerate(p))<=0:
        return False
    p=trim(p)
    if len(p)==1:
        return True
    sequence=[p,[j*p[j] for j in range(1,len(p))]]
    while True:
        a,b=sequence[-2].copy(),sequence[-1]
        while len(a)>=len(b):
            q=a[-1]/b[-1]
            for i in range(1,len(b)+1):
                a[-i]-=b[-i]*q
            trim(a)
        if not a:
            break
        sequence.append([-v for v in a])
    return signs_at(F(0))==signs_at(t)


def interpolate(f):
    # Newton interpolation at 0,1,2,3,4.
    values=[f(F(i)) for i in range(5)]
    powers=[F(1)]
    result=[F(0)]*5
    for i in range(5):
        for j,x in enumerate(powers):
            result[j]+=values[0]*x
        powers=[(a-i*b)/(i+1) for a,b in zip([0]+powers,powers+[0])]
        values=[q-p for p,q in zip(values,values[1:])]
    assert f(F(5))==sum(y*5**i for i,y in enumerate(result))
    return result


def whole_simplex(d,n):
    b=F(d+1-n,d)
    e=1-b
    theta=F(n,d+1)
    assert 0<theta<F(1,2) and e==(1-b/n)*theta
    v=theta/(1+root_lo((1-2*theta)*(1-d*theta/n)))
    tau=2*v*(1-v)
    s=(1-b/n)*(tau-theta)/(1-2*tau)
    z=(b/n+s*s)/(b*b)
    assert 0<v<F(1,2) and theta<=tau<F(1,2) and 0<=z<1
    assert 1+s<=2*b*(1+root_lo(1-z))
    T=n*b
    P=F(5,4)
    assert T+P>=5
    H=F(4,3)+F(19,2)/(T*root_lo(root_lo(T)))
    v0=max(F(0),(4*b*b/(e+s)**2-H)/(T+P))
    C=P+(5-P)/(1+F(3,2)*v0)
    def polynomial(x):
        # Clear denominators only after writing the criterion in its
        # original scale, with the true b instead of a dyadic surrogate.
        G=e-(1-b/n)*x
        D=(n-d*x)*(1-2*x)
        S=d*x*G
        return (4*b*b*D**2-4*b*(1+P/T)*n*S*G*(n-d*x)
                -H*(e*D+S)**2-C*(e*D-S)**2)
    assert sturm(interpolate(polynomial),theta),(d,n)


def branches():
    cores=set()
    for fn in ('finite_bridge_switch_cores','finite_bridge_extension_cores'):
        for h,m,l,r,*_ in data(fn):
            cores.add((int(h),int(m),F(l),F(r)))
    counts=Counter()
    seen=set()
    for name in ('cells1','cells2','center_cells1','frontier1'):
        for d,n,h,tag,m,l,r in data('universal_geom_'+name):
            d,n,h=map(int,(d,n,h))
            assert (d,n) not in seen
            seen.add((d,n))
            counts[tag]+=1
            if tag=='whole':
                assert h==0 and m==l==r=='' and 1<n<=d//2
                whole_simplex(d,n)
                continue
            m,l,r=int(m),F(l),F(r)
            assert 4<=h<n and 2*h<=d
            if tag=='base':
                assert m in (2*h-1,2*h) and (l,r)==(m-1,m)
            else:
                assert tag=='switch' and (h,m,l,r) in cores
            D=d-2*h+1
            a=h*(2*n*(d-h)-D)
            Q=h*D*(4*n*(d-h)*(n-h)+h*D)
            c=2*n*(h-1)
            def compare(x):
                s=a-c*x
                return -1 if s<0 or s*s<Q else int(s*s>Q)
            def X_from_J(j):
                return h*((d-h)*j+(h-1))/(d-h+(h-1)*j)
            assert compare(F(n*d,2*n-1))>0 and compare(d)<0
            assert compare(d+1-n)>=0 and compare(F(n*(d-n),n-1))>=0
            assert compare(F(n*(d-m),m-1))<=0
            assert compare(X_from_J(l))>=0 and compare(X_from_J(r))<=0
    for d,l,r in data('finite_bridge_anchor'):
        assert all(x!=int(d) or n<int(l) or (r and n>int(r)) for x,n in seen)
    return len(seen),len({d for d,n in seen}),dict(counts)


def dispersion():
    rng=Random(20261224)
    samples=points=0
    for _ in range(300):
        d=rng.randrange(13,45)
        n=rng.randrange(8,min(21,d))
        b=F(rng.randrange(72,90),100)
        e=1-b
        k=2*b-1-b/n
        def g(t):
            return e-k*t/(1-2*t)
        y=[F(rng.randrange(1,250),1000) for i in range(d)]
        T=sum(y)
        t=T/d
        u=max(y)
        A=n-T
        s=sum(v*g(v) for v in y)/A
        if A<2 or s<=0 or s+g(u)<0:
            continue
        total=A*s*s+sum(v*g(v)**2 for v in y)
        dev=[]
        var=sum((v-t)**2 for v in y)
        for v in y:
            D=t*g(t)+(g(t)-k*t/(1-2*t)**2)*(v-t)-v*g(v)
            assert D==k*(v-t)**2/((1-2*t)**2*(1-2*v))
            assert v*(g(v)-g(t))**2==(e-g(v))*D
            dev.append(D)
        assert sum(dev)==T*g(t)-A*s
        assert total<=A*s*s+(e+g(u))*A*s-e*g(u)*T
        assert total<=A*s*s+T*g(t)**2+(e-g(u)-2*g(t))*sum(dev)
        assert var<=(1-2*t)**2*sum(dev)/k
        if u>min(y):
            assert (min(y)-t)**2<=var-(u-t)**2
        f=[v*v/(1-2*v) for v in y]
        z=sum(f)
        L=2*u*(1-u)/(1-2*u)**2
        assert z==(e*T-A*s)/k and sum(v*v for v in f)<=z*z/d+L*L*var
        samples+=1
        points+=d
    return samples,points


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Do not use -O')
    print('branch comparisons and strict Sturm checks',*branches(),flush=True)
    print('dispersion samples and targets',*dispersion())
    print('PASS')
