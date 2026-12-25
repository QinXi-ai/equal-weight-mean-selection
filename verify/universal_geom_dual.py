"""Exact conditioning on two distinct extremal labels of the tail."""
from math import ceil,floor
from itertools import product
from universal_geom_four import F,ZERO,ONE,HALF,lo,hi,sqrt


class Band:
    __slots__=('a','b')

    def __init__(self,a,b=None):
        self.a=a
        self.b=a if b is None else b
        assert self.a<=self.b

    def __add__(self,t):
        if isinstance(t,Band):return Band(self.a+t.a,self.b+t.b)
        return Band(self.a+t,self.b+t)

    __radd__=__add__

    def __neg__(self):
        return Band(-self.b,-self.a)

    def __sub__(self,t):
        return self+(-t)

    def __rsub__(self,t):
        return -self+t

    def __mul__(self,t):
        if isinstance(t,Band):
            ends=self.a*t.a,self.a*t.b,self.b*t.a,self.b*t.b
            return Band(min(ends),max(ends))
        if t>=0:return Band(self.a*t,self.b*t)
        return Band(self.b*t,self.a*t)

    __rmul__=__mul__

    def __truediv__(self,t):
        if isinstance(t,Band):
            assert t.a>0
            return self*Band(ONE/t.b,ONE/t.a)
        assert t>0
        return Band(self.a/t,self.b/t)

    def square(self):
        return Band(max(ZERO,self.a,-self.b)**2,max(abs(self.a),abs(self.b))**2)

    def outward(self):
        return Band(lo(self.a),hi(self.b))

    def middle(self):
        return F(round((self.a+self.b)*2048),4096)

    def ends(self):
        return self.a,self.b


def phi(s):
    r=s-floor(s)
    return r*(1-r)


def neighbours(p):
    a,b=p.ends()
    x,y=phi(a),phi(b)
    spread=Band(min(x,y) if floor(a)==floor(b) else ZERO,
                max(x,y) if floor(a+HALF)==floor(b+HALF) else F(1,4))
    # J/P = 2j-j(j+1)/P is increasing on [j,j+1].
    return spread,Band(a-1+x/a,b-1+y/b)


def adjacent(core,body,hints,bounds,P,V,D,mu,joint):
    """Two independent neighbouring pairs in the state with no selected mark.

    X denotes size times mass. For actual amplitudes -a and +u, the
    totals (a+u) X are P(u-mu)+D and P(a+mu)-D. No common middle
    size is required.
    """
    selected,xi0,xi1=joint
    if min(P.a-4,V.a,D.a)<=0:return False
    q=P-1+V/P
    ratio=D/P
    def test(i,j,a,u,z):
        A=(u-z)/(i*(i+1))+(a+z)/(j*(j+1))
        B=(u-z)/(i+1)+(a+z)/(j+1)
        C=F(1,j+1)-F(1,i+1)
        # a+u + A J - 2 B P + 2 C D, first on the conditional box.
        p=min(P.b,max(P.a,HALF+B/A))
        direct=a+u+A*(p*(p-1)+V.a)-2*B*p+2*min(C*D.a,C*D.b)
        if direct>=0:return True
        # Retain the correlation between J,P,D by returning to the
        # unconditional moments of the full tail.
        def value(s):
            k=floor(s)
            return a+u+A*k*(2*s-k-1)-2*B*s
        c=a+u+2*min(C*xi0,C*xi1)
        for q0,q1,s0,s1 in selected:
            top=max([value(s0),value(s1)]+
                    [value(k) for k in range(ceil(s0),floor(s1)+1)])
            c-=max(q0*top,q1*top)
        return core.gap(*bounds,A,B,C,c)>=0
    def pair(a,u):
        if u<=mu.b or a+mu.a<=ratio.b:return None
        neg=1+q/(1+ratio/(u-mu))
        pos=1+q/(1-ratio/(a+mu))
        def support(v):
            l,h=int(floor(v.a)),int(ceil(v.b))
            return (l,max(l+1,h))
        left,right=support(neg),support(pos)
        if left[0]<=4 or right[1]>core.n:return None
        return left,right
    def proposal(k,sign):
        return hints.proposal(int(k),int(k),sign)
    a=proposal(floor(P.a),-1)
    u=proposal(ceil(P.b)+1,1)
    for _ in range(5):
        choice=pair(a,u)
        if not choice:return False
        left,right=choice
        if not hints.possible(*left,-float(a)):
            a=min(a,hints.proposal(*left,-1))
            continue
        if not hints.possible(*right,float(u)):
            u=min(u,hints.proposal(*right,1))
            continue
        if not all(test(i,j,a,u,z) for i,j,z in
                   product(range(*left),range(*right),mu.ends())):return False
        return body.check(*left,-a) and body.check(*right,u)
    return False


def body_box(core,total,z,x,loss,W,hs,parts):
    """False excludes the geometric subbox. None leaves it unresolved."""
    d,k=core.d,core.k
    n=d-2
    tl,tu=(total/d).ends()
    T=total-z-x
    l,u=T.ends()
    if l<=4 or 2*u>=n or x.b>=HALF:return None
    pay=k*max(ZERO,x.a-tu)**2/((1-2*tu)**2*(1-2*x.a))
    displacement=(z+x-(total*2)/d).square().a
    shift=k*displacement/((1-2*tl)**2*(n-2*l))
    rem=W-loss-pay-shift
    if rem<0:return False
    tl,tu=l/n,u/n
    dev=hi(rem*(1-2*tl)**2/k)
    radius=sqrt(dev*dev+dev*(1-2*tl))
    y2=max(z.a,tl-dev-radius)
    x2=min(x.b,tu-dev+radius)
    if y2>x2 or x2<tl or y2>tu:return False
    G=hs/T
    g0=max(core.g(tu)-rem/l,G.a)
    g1=min(core.g(tl),G.b)
    if g0>g1:return False
    B=1-core.b/core.n-2*g1
    if B<=0:return None
    Xi=hi((core.eta-core.g(x2))*rem)
    C=hi(Xi/(l*l*k*(1-2*x2/l)**2))
    body=core.shape_type(l,u,x2,y2,core.g,g0,g1,B,1-core.b/core.n-2*g0,
                         C,Xi,n,hi(dev*(1-2*y2)),parts)
    body.separate=True
    return body


def data(total,H,D,beta,z,x,gz,gx):
    T=total-z-x
    erased=z*(gz+beta)+x*(gx+beta)
    residual=D-erased
    edge=1-beta-gz-gx
    if edge.a<0 or max(gz.b,gx.b)>=1:return None
    qz=(z*(1-gz)).outward()
    qx=(x*(1-gx)).outward()
    az=(x*edge/(1-gz)).outward()
    ax=(z*edge/(1-gx)).outward()
    p11=(z*x*edge).outward()
    p10=(qz*(1-az)).outward()
    p01=(qx*(1-ax)).outward()
    p0=(1-qz-qx+p11).outward()
    if (p0.a<=0 or max(az.b,ax.b)>=1
        or min(p10.a,p01.a,p11.a)<0):return None
    def mark(y,g,q,a):
        offset=1-q-((total-y)*beta+g*(H-y*g))/(1-g)
        mass=((T-1)*(g+beta)-residual)/(1-g)
        return offset.outward(),mass.outward(),a
    return ((p0,p10,p01,p11),mark(z,gz,qz,az),mark(x,gx,qx,ax),
            erased.outward(),residual.outward())


def shift_corners(core,body,hints,P,V,D,mu):
    """Apply the three-size corner interpolation at each shift endpoint."""
    from universal_geom_rotate import reference,raw_kernel,rotated,slopes,trial_grid
    m=round((P.a+P.b)/2)
    if m<=5 or m>=core.n:return False
    qs=(P-1+V/P).outward()
    hs=(D/P).outward()
    weight=lo((V.a+(P-m).square().a)/P.b)
    if weight<=0:return False
    sizes=m-1,m,m+1
    ints=tuple((k,k) for k in sizes)
    for q,h in product(qs.ends(),hs.ends()):
        den=2*m-1+weight-q
        if den<=0:return False
        p=F(m*m)/den
        v=p*(q+1-p)
        d=p*h
        ref=reference(p,v,d,m)
        if not ref:return False
        weights=ref[0]
        fp,fv,fd=float(p),float(v),float(d)
        fw=tuple(map(float,weights))
        for shift in mu.ends():
            offset=float(shift)
            for i in trial_grid(hints,fp,fv,fd,m,fw,ints,offset=offset):
                ls,c,r=slopes(fp,fv,fd,m,fw,i/10)
                rows=rotated(ls,c,r,False)
                if not rows or not all(raw_kernel(hints,k,k,t+offset,a+b*offset,b,exact=False)
                                       for k,(t,a,b) in zip(sizes,rows)):continue
                ls,c,r=slopes(p,v,d,m,weights,F(i,10))
                rows=rotated(ls,c,r)
                extra=3*body.x+abs(shift)
                if (not rows or r*(1-body.x)
                    <2*abs(c)*((1+abs(shift))*body.x+extra)+extra**2):continue
                if all(raw_kernel(body,k,k,t+shift,
                       (Band(*a)+Band(*b)*shift).ends(),b)
                       for k,(t,a,b) in zip(sizes,rows)):break
            else:return False
    return True


def solve(core,Hint,body,bounds,P,V,D,marks,d11,m11,verbose=False):
    (p0,p10,p01,p11),lz,lx,erased,_=marks
    def single(mark):
        d,m,a=mark
        return ((d-a*d11)/(1-a)).outward(),((m-a*m11)/(1-a)).outward()
    hints=Hint(body)
    selected=[]
    tasks=[]
    cost=Band(ZERO)
    displacement=Band(ZERO)
    ma=Band(ZERO)
    terms=[]
    for weight,count,(d,m) in ((p10,1,single(lz)),(p01,1,single(lx)),
                              (p11,2,(Band(d11),Band(m11)))):
        s=P+d
        ps=s-count
        if ps.a<=4 or ps.b>core.n-count:return False
        k0,k1=int(floor(ps.a)),int(ceil(ps.b))
        for lam in (m/ps).outward().ends():
            if not hints.possible(k0,k1,float(lam)):
                if verbose:print('dual tilt',count,k0,k1,float(lam))
                return False
            tasks.append((k0,k1,lam))
        spread,a=neighbours(ps)
        wm=weight*m
        terms.append((wm,a))
        selected.append((*weight.ends(),*s.ends()))
        displacement+=weight*d
        cost+=weight*(spread+d.square())
        ma+=wm*a
    P0=(P-displacement/p0).outward()
    V0=((V-cost-displacement.square()/p0)/p0).outward()
    if P0.a<=4 or P0.b>core.n or V0.a<=0:return False
    c0=(P0-1+V0/P0).outward()
    mu=(-ma/(p0*P0*c0)).outward()
    xi=(sum(wm*(1-a/c0) for wm,a in terms)-erased).outward()
    D0=((D+xi)/p0).outward()
    if D0.a<=0:return False
    if verbose:
        print('dual pivot',*(float(v) for t in (P0,V0,D0,mu) for v in t.ends()))
    if not core.pivot(body,hints,*bounds,*P0.ends(),*V0.ends(),*D0.ends(),
                      mu.ends(),(selected,*xi.ends())):
        if not (getattr(core,'covered',False)
                and shift_corners(core,body,hints,P0,V0,D0,mu)):return False
    return all(body.check(*task) for task in tasks)


def pair(core,Hint,shape,L,U,w,W,pl,ph,vl,vh,dl,dh,verbose,context):
    upper,y,zhi,loss,hl,hh=context
    total,H=Band(L,U),Band(hl,hh)
    z=Band(y,zhi)
    gz=Band(core.g(zhi),core.g(y))
    P,V,D=Band(pl,ph),Band(vl,vh),Band(dl,dh)
    bounds=(L,U,w,W)
    beta=core.b/core.n
    parts=max(8,len(shape.parts))
    lower=L/core.d
    stack=[(lower,upper,6)]
    while stack:
        a,b,depth=stack.pop()
        x=Band(a,b)
        gx=Band(core.g(b),core.g(a))
        body=body_box(core,total,z,x,loss,W,H-z*gz-x*gx,parts)
        if body is False:continue
        if body is not None:
            marks=data(total,H,D,beta,z,x,gz,gx)
            if marks:
                _,lz,lx,_,residual=marks
                d11=(lz[0]+lx[0]).middle()
                m11=(lz[1]+lx[1]+residual).middle()
                if solve(core,Hint,body,bounds,P,V,D,marks,d11,m11,
                         verbose and not depth):continue
        if not depth:
            # Traverse from the upper end. If all larger maxima have
            # already been handled, a single cap covers the rest.
            if b<upper and (getattr(core,'covered',False)
                            or getattr(core,'clip_dual',False)):
                core.clipping=True
                try:
                    if core.evaluate(*bounds,div=parts,ybox=(y,zhi),xcap=b):
                        return 'dual'
                finally:
                    core.clipping=False
            if verbose:print('dual fail',float(a),float(b))
            return None
        mid=(a+b)/2
        stack.extend(((a,mid,depth-1),(mid,b,depth-1)))
    return 'dual'
