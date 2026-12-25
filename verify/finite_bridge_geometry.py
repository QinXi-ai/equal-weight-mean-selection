"""An exchange and water-level test for finite budgets.

The only floating-point operation chooses a candidate lower branch in search.
Verification uses rational comparisons and dyadic enclosures for radicals.
"""
from collections import Counter
from csv import reader
from fractions import Fraction as F
from math import lcm, sqrt
from pathlib import Path
from finite_bridge_rows import X_interval, cutoff, merge
from finite_bridge_switch import load_bands, write_rows
from outward import I, UNIT

S=1<<52


def lower(t):
    return F(t.lo*S//UNIT,S)


def upper(t):
    return -lower(-t)


def product(a,b):
    x,y=a
    u,v=b
    return x*u,x*v+y*u,y*v


def square4(q):
    a,b,c=q
    return a*a,2*a*b,b*b+2*a*c,2*b*c,c*c


def left_half(x):
    # (1+s)^4 P(s/(1+s)), s>=0.
    a,b,c,d,e=x
    return a,4*a+b,6*a+3*b+c,4*a+3*b+2*c+d,a+b+c+d+e


def positive(q,depth=13):
    # The two children cover [0,1] in r and in 1/r, respectively.
    if min(q)>=0:return True
    if min(q[0],q[-1])<0 or sum(q)<0 or not depth:return False
    return positive(left_half(q),depth-1) and positive(left_half(q[::-1]),depth-1)


def polynomial(b,n,theta,t0,t1,N,A,C):
    """Prove J*b*(b-n*sigma*g) >= (eta+sigma)^2 throughout [t0,t1].

    g=(1-b/n)*(theta-t)/(1-2t), sigma=N*t*g/(A-C*t), and
    J=1-(2*n*b-1)^(-2). b is represented by its numerator over S.
    """
    if t0>=t1:return True
    assert 0<=t0<t1<=theta<F(1,2) and A>0 and N>=0
    assert A>=C*t1
    scale=lcm(N.denominator,A.denominator,C.denominator)
    N,A,C=(int(z*scale) for z in (N,A,C))
    L=lcm(theta.denominator,t0.denominator,t1.denominator)
    t=(int(t0*L),int(t1*L))
    top=int(theta*L)
    g=tuple((n*S-b)*(top-x) for x in t)
    v=tuple(n*S*(L-2*x) for x in t)
    D=tuple(A*L-C*x for x in t)
    dv=product(D,v)
    ng=tuple(N*x for x in product(t,g))
    h=tuple((S-b)*x+S*y for x,y in zip(dv,ng))
    ntd=tuple(N*x for x in product(t,D))
    gg=product(g,g)
    cross=[0]*5
    for i,a in enumerate(ntd):
        for j,c in enumerate(gg):
            cross[i+j]+=a*c
    Q=(2*n*b-S)**2
    j0,j1=b*(Q-S*S),S*Q
    return positive(tuple(j0*S*(b*x-S*n*y)-j1*z
                          for x,y,z in zip(square4(dv),cross,square4(h))))


class Geometry:
    def __init__(self,d,n,X):
        self.d=d
        self.n=n
        b=(X/d).lo*S//UNIT
        self.b=b
        self.lam=B=F(b,S)
        self.eta=1-B
        self.kappa=2*B-1-B/n
        theta=min(F(n,d+1),(1-B)/(1-B/n))
        self.theta=theta
        # The water bound with at least one high label. In the all-low
        # case only the uniform regular-simplex law is needed.
        w=I(theta)/(1+I((1-2*theta)*(1-d*theta/n)).sqrt())
        self.tau=tau=upper(2*w*(1-w))
        # At exact equality theta=n/(d+1) the dyadic b may be slightly
        # smaller than the true b. Use u*(tau-theta) to avoid a loss.
        self.sigma=sigma=(1-B/n)*(tau-theta)/(1-2*tau)
        c=(B/n+sigma*sigma)/(B*B)
        self.split=(0<tau<F(1,2) and 0<=sigma and c<1 and
                    1+sigma<=2*B*(1+I(1-c).sqrt()))
        self.stats=Counter()

    def test(self,t0,t1,N,A,C):
        self.stats['quartics']+=1
        return polynomial(self.b,self.n,self.theta,t0,t1,N,A,C)

    def level(self,m,M,T):
        # m slots, each at most M, with aggregate mass at least T.
        theta=self.theta
        n=self.n
        assert m*theta<=n and M>=self.tau and 0<=T<=n
        if T>m*M:return True
        stop=min(theta,T/m)
        return (self.test(F(0),stop,m*M-T,n*M,n+m*M-T) and
                self.test(stop,theta,F(m),F(n),F(m)))

    def whole(self):
        # For a nonuniform target at most d labels are low.
        return self.test(F(0),self.theta,F(self.d),F(self.n),F(self.d))

    def small(self):
        # If no target is larger than 1/(2*b).
        return self.level(self.d+1,1/(2*self.lam),F(self.n))

    def exchange(self,a,c,z):
        """a<=largest target<=c. Rule out any second target above z."""
        b=self.lam
        n=self.n
        k=self.kappa
        cap=1/(4*b-1/a)
        if cap<=z:return 'pair'
        r=self.eta+upper(I(b*(1/a-F(1,n))).sqrt())
        if 2*b*z-k*z*z>=r:return 'anchor'
        disc=b*b-k*r
        if disc>0:cap=min(cap,r/(b+lower(I(disc).sqrt())))
        if cap<=z:return 'anchor'
        T=n-c
        factor=self.d-n+1+2*cap*(n-1)-2*T
        left=r-2*b*z+k*z*z
        if (T>(n-1)*cap and left*max(0,factor) <
                2*(1-cap)*k*z*(T-(n-1)*cap)):
            return 'repeats'
        if cap<F(1,2) and self.cross(a,T,z,cap):return 'cross'
        return None

    def cross(self,a,T,z,cap):
        """Use the actual anchor/tail cross moment in the exchange."""
        b=self.lam
        n=self.n
        h=2-F(1,n)
        def test(x,u):
            E=0
            if T>(n-1)*u:
                factor=self.d-n+1+2*(n-1)*u-2*T
                if factor<=0:return True
                E=min(x/2,x*(T-(n-1)*u)/factor)
            L=h*x-(h-1/b)*x*x+2*(1-x)*(h-1/b)*E+1-1/b
            if L<=0:return False
            # The exchange has e_i on its right. After squaring, the
            # coefficient of e_i in I is 1-(3-2t)(1-2t), which changes
            # sign. Check monotonicity of the *difference* before using E.
            r=1/a-F(1,n)
            if 4*(1-u)*L<r*(1-(3-2*u)*(1-2*u)):return False
            def discriminant(t,q):
                return ((1-t)**2*q-(1-2*t)*t+(3-2*t)*(h-q)*t*t
                        +(1-(3-2*t)*(1-2*t))*(h-q)*E)
            Imax=max(discriminant(t,q) for t in (x,u) for q in (1,1/b))
            return L*L>r*Imax
        if test(z,cap):return True
        # Split near the smallest possible value. A failed interval is
        # harmless because the water-level criterion can still apply.
        first=z+(cap-z)/8
        mid=(z+cap)/2
        return test(z,first) and test(first,mid) and test(mid,cap)

    def certify(self,z,depth=8,trace=None):
        if not self.split:return 'split'
        if self.whole():return 'whole'
        if not self.small():return 'no_anchor'
        if z is None:return 'core'
        stack=[(1/(2*self.lam),F(self.n),depth)]
        while stack:
            a,c,h=stack.pop()
            mode=self.exchange(a,c,z)
            if mode is None:
                M=max(self.tau,1/(4*self.lam-1/a))
                if self.level(self.d,M,self.n-c):
                    mode='level'
                elif h:
                    mid=(a+c)/2
                    # Try the high endpoint of the failure range first.
                    stack.extend(((a,mid,h-1),(mid,c,h-1)))
                    continue
                else:
                    if trace is not None:trace.append(('fail',a,c))
                    return 'gap'
            self.stats[mode]+=1
            if trace is not None:trace.append((mode,a,c))
        return 'exchange'


def candidates():
    index={}
    for fn in ('finite_bridge_switch_cores.csv','finite_bridge_extension_cores.csv'):
        with Path(fn).open(encoding='ascii') as f:
            rows=reader(f)
            next(rows)
            for h,m,a,c,*rest in rows:
                index.setdefault(int(h),[]).append((int(m),F(a),F(c)))
    return {h:sorted(set(data)) for h,data in index.items()}


def core(d,n,h,k,J,index):
    if h<4 or 2*h>d or h>n:return None
    z=F(1,n)
    for m in (2*h-1,2*h):
        if k>=m and cutoff(d,h,m-1)<=z<=cutoff(d,h,m):
            return 'base',m,F(m-1),F(m)
    for m,a,c in index.get(h,()):
        if k<m or m>d:break
        if J<a or J>c:continue
        if k>=m and cutoff(d,h,a)<=z<=cutoff(d,h,c):
            return 'switch',m,a,c
    return None


def choose(d,n):
    # Search hint only.
    best=n/(2*n-1)
    h=1
    for p in range(2,min(n,d//2)+1):
        D=d-2*p+1
        r=p*D*(4*n*(d-p)*(n-p)+p*D)
        x=(p*(2*n*(d-p)-D)-sqrt(r))/(2*d*n*(p-1))
        if x>best:
            best=x
            h=p
    return h


def cell(d,n,h,index,trace=None):
    assert 2<=h<=n and 2*h<=d
    X=X_interval(d,h,F(1,n))
    # Compare the adjacent root to d+1-n exactly, including equality.
    D=d-2*h+1
    U=h*(2*n*(d-h)-D)-2*(h-1)*n*(d+1-n)
    if U<0 or U*U<h*D*(4*n*(d-h)*(n-h)+h*D):return 'branch',None
    X=I.raw(max(X.lo,(d+1-n)*UNIT),X.hi)
    b=X/d
    if not (b<1 and 2*b>1+b/n):return 'branch',None
    g=Geometry(d,n,X)
    k=1+(d-1)/(1+X/n)
    assert k<=d
    branch=None
    z=None
    if k<=n and h<n and k>=2*h-1:
        J=((d-h)*X-(h-1)*h)/(h*(d-h)-(h-1)*X)
        branch=core(d,n,h,k,J,index)
        if branch:
            z=lower(1-b/(1+b/n))
    tag=g.certify(z,trace=trace)
    if tag=='exchange':
        return tag,branch
    return tag,None


def search(d0,d1,base,index,report=print):
    stats=Counter()
    rows=[]
    for d in range(d0,d1+1):
        begin=len(rows)
        for n in range(max(11,int(d**(2/3))),int(3*d**(2/3))+2):
            if any(a<=n and (c is None or n<=c) for a,c in base.get(d,())):continue
            h=choose(d,n)
            if h==1:continue
            tag,branch=cell(d,n,h,index)
            stats[tag]+=1
            if tag in ('whole','exchange'):
                rows.append((d,n,h,tag,*(branch or ('','','',''))))
        if d0==d1 or d%20==0:
            report('d',d,'new',len(rows)-begin,'cumulative',len(rows),dict(stats))
    return rows


def baseline():
    out={}
    for d,l,r in load_bands('finite_bridge_expanded.csv'):
        out.setdefault(d,[]).append((l,r))
    return out


def merged(rows,base):
    out={d:list(v) for d,v in base.items()}
    for d,n,*_ in rows:
        out.setdefault(d,[]).append((n,n))
    return [(d,l,r) for d,v in sorted(out.items()) for l,r in merge(v)]


HEAD=('d','n','h','method','core','m','left','right')


def verify(path,base,index):
    data=[]
    seen=set()
    with Path(path).open(encoding='ascii') as f:
        rows=reader(f)
        assert tuple(next(rows))==HEAD
        for sd,sn,sh,tag,mode,sm,sl,sr in rows:
            d,n,h=int(sd),int(sn),int(sh)
            assert (d,n) not in seen
            assert not any(a<=n and (c is None or n<=c) for a,c in base.get(d,()))
            seen.add((d,n))
            assert tag in ('whole','exchange')
            branch=(mode,int(sm),F(sl),F(sr)) if mode else None
            assert cell(d,n,h,index)==(tag,branch)
            data.append((d,n,h,tag,mode,sm,sl,sr))
    return data


if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Do not use -O')
    args=sys.argv
    index=candidates()
    base=baseline()
    if args[1]=='cell':
        d,n=map(int,args[2:4])
        h=int(args[4]) if len(args)>4 else choose(d,n)
        t=[]
        print(d,n,h,cell(d,n,h,index,t))
        for mode,a,c in t:print(mode,float(a),float(c))
    elif args[1]=='search':
        data=search(int(args[2]),int(args[3]),base,index,
                    lambda *a: print(*a,flush=True))
        write_rows(args[4],HEAD,data)
        write_rows(args[5],('d','lo','hi_empty_means_infinity'),merged(data,base))
        print('total',len(data),dict(Counter(x[3] for x in data)))
    elif args[1]=='expand':
        with Path(args[4]).open(encoding='ascii') as f:
            r=reader(f)
            assert tuple(next(r))==HEAD
            old=[(int(d),int(n),int(h),*v) for d,n,h,*v in r]
        done={}
        for d,l,u in merged(old,base):
            done.setdefault(d,[]).append((l,u))
        data=search(int(args[2]),int(args[3]),done,index,
                    lambda *a: print(*a,flush=True))
        print('new',len(data))
        data=sorted(old+data)
        write_rows(args[5],HEAD,data)
        write_rows(args[6],('d','lo','hi_empty_means_infinity'),merged(data,base))
        print('total',len(data),dict(Counter(x[3] for x in data)))
    elif args[1]=='check':
        data=verify(args[2],base,index)
        assert merged(data,base)==load_bands(args[3])
        print('PASS disjoint geometric budget cells',len(data),
              'dimensions',len(set(x[0] for x in data)),
              'methods',dict(Counter(x[3] for x in data)))
    else:raise ValueError('cell, search or check')
