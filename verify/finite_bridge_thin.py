"""Budget intervals via one thinning layer and one residual rank-one curve.

All numerical inferences here use outward dyadic intervals or integers.
Finite integer ranges are inclusive. An empty upper endpoint means infinity.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from csv import reader
from finite_bridge_rotate import (I, UNIT, Geometry, choose, X_interval, lower,
        upper, low, high, plus, mul, times, proves, fraction, slice_bound,
        load_bands, write_rows, rotate, der, value, positive, comb)
from finite_bridge_rows import merge


def rightmost(poly,endpoint,width):
    """Homogeneous z >= width/(endpoint-width), where |u|=endpoint*z/(1+z)."""
    a=I(width)/(endpoint-width)
    powers=[I(1)]
    out=[I(0)]*len(poly)
    for j,v in enumerate(poly):
        for i in range(j+1):out[i]=out[i]+v*powers[j-i]*comb(j,i)
        powers.append(powers[-1]*a)
    return positive(out,14)


def center_nonnegative(poly,width):
    # On either side of the origin the sign of every monomial is known.
    # Tighten the polynomial before changing basis.
    return all(proves([low(v if sign==1 or j%2==0 else -v)
                       for j,v in enumerate(poly)],I(0),I(width),21)
               for sign in (1,-1))


def curve(m,h,k,g,p,t,cap,log=None,*,H0=None,moment=None,secondary=None,fine=None,broad=None):
    """u=x/tstar-1, g=1-2*tstar, G=g-(1-g)u, L=1-u^2/G.

    The equal-marginal total mean is a*L+v*(1+u-L) and the
    corresponding negative coefficient has the same two features.
    """
    j=h-1
    s=1-t
    if moment is None:
        if H0 is None:H0=(2*p-h)/g
        a=k+(p-k)/t
        v=(p+(H0-h)/2)/t
    else:
        a,v,c11=moment
    y=a/m
    dy=v/m
    w=(((a/m-F(j,m-1))**2)+F(j*(m-h),m*(m-1)**2)).sqrt()
    dw=(y-F(j,m-1))*dy/w
    # Every curve is allowed to run all the way up to L=0 if cap is None.
    r=high(g) if cap is None else high(2*cap/(1-g)-1)
    l=I(-1)
    G=[g,g-1]
    A=[g*y,g*dy-y]
    C=[g*w,g*dw-w]
    U=[I(1),I(1)]
    UA=mul(U,A)
    UC=mul(U,C)
    if log is not None:log.append(('curve',a,v,w,dw,g,r,t))
    if not (g>0 and g<1 and r>0 and value(G,r)>0):return None
    if fine is None:
        if not (value(C,l)>0 and value(C,r)>0):return None
    else:
        if not (value(A,l)>0 and value(A,r)>0 and
                proves(plus(times(I(1)-F(1,1<<25),G),times(-1,UA)),l,r)
                and proves(plus(A,C),l,r)
                and proves(plus(G,times(-1,UA),UC),l,r)):
            return None
    if not all(proves(row,l,r) for row in
               (plus(A,times(-1,C)),plus(G,times(-1,UA),times(-1,UC)))):
        return None
    cc=mul(C,C)
    N=mul(U,cc)
    H=plus(mul(A,plus(G,times(-1,UA))),N)
    # The gap 1-m*W^2/D. At u=0 use contact identities before rounding.
    phi=(a-j)*(h-a)
    slope=(2*h-1-2*a)*v
    Z0=g*g*phi/m
    Z1=(g*g*slope+(g*g-2*g)*phi)/m
    H[0]=g*g*(a*(m-a)-phi)/(m*(m-1))
    # Cubic Hermite coefficients from the contact to each endpoint.
    # This avoids cancellations of Z at the contact and W at L=0.
    def branch(u):
        a1=(g-u)*y+u*g*dy
        c1=(g-u)*w+u*g*dw
        g1=value(G,u)
        T=a1*a1+(m-1)*c1*c1
        z=a1*g1-(1+u)*T
        dz=A[1]*g1+a1*G[1]-T-2*(1+u)*(a1*A[1]+(m-1)*c1*C[1])
        zc=[Z0,3*Z0+u*Z1,3*z-u*dz,z]
        wc=[C[0],c1]
        gc=[g,g1]
        hc=plus(zc,times(m,mul([I(1),1+u],wc,wc)))
        hc[0]=H[0]
        return zc,hc,mul(wc,wc,gc,gc,[I(1),I(2),I(1)])
    arcs=[branch(l),branch(r)]
    c0=low(Z0/H[0])
    if not c0>0:return None
    gap=None
    for shrink in (F(1,128),F(1,64),F(1,40),F(1,32),F(1,24),F(1,16),F(1,8)):
        c=low(c0*(1-shrink))
        if all(positive(plus(zc,times(-c,hc)),16) for zc,hc,_ in arcs):
            gap=c
            break
    if gap is None:return None
    if fine is not None:
        gap=fine.sharpen(arcs,gap,c0)
    R=high((1-gap)/m)
    if not ((m-1)*R>=F(1,2) and m*R<1):return None
    if log is not None:log.append(('spectral',c0,gap))
    # B/H >= sum R_i for a fixed coordinate. H-B denotes the complementary
    # gap. Write it via Z to preserve the contact on a parameter box.
    Q=[times(I(1)/m,plus(zc,times((m-1)*(1-m*R),hc))) for zc,hc,_ in arcs]
    P=[plus(times(4,mul(qc,plus(hc,times(-1,qc)))),times(-1,tg))
       for qc,(_,hc,tg) in zip(Q,arcs)]
    if all(positive(row,14) for row in P):return -1
    GG=mul(G,G)
    G2=plus(GG)
    widths=((v,v) for v in (F(1,12),F(1,8),F(1,6),F(1,5),F(1,4),F(1,3)))
    if fine is not None:
        widths=fine.arcs(P,Q,arcs,G,C,H,r,log)
    closed_right=getattr(fine,'closed_right',False)
    for wl,wr in widths:
        width=max(wl,wr)
        left=I(-wl)
        right=I(wr)
        if closed_right:
            # The central interval reaches the upper endpoint. There is
            # no right exterior. All central checks below include the cap.
            assert right.lo==r.lo and right.hi==r.hi and 0<wl and wl<1
        elif not right<r:break
        if not rightmost(P[0],I(1),wl):continue
        if not closed_right and not rightmost(P[1],r,wr):continue
        obj=fraction if fine is None else fine.box
        rat=obj(mul(C,G),H,left,right)
        if rat is None or not (rat>0 and rat<1):continue
        f=low((1+(1-high(rat)**2).sqrt())/2)
        test=[plus(qc,times(f-1,hc)) for qc,(_,hc,_) in zip(Q,arcs)]
        if not rightmost(test[0],I(1),wl):continue
        if not closed_right and not rightmost(test[1],r,wr):continue
        Y=obj(UA,G,left,right)
        W=obj(UC,G,left,right)
        D=obj(mul(U,H),GG,left,right)
        if log is not None:log.append(('central',width,Y,W,D,rat))
        if any(x is None for x in (Y,W,D)):return None
        if not (Y>0 and Y<1 and W>0 and D>0):return None
        num=plus(times(dy,GG),[I(0),2*g*(dy-y),(g-1)*(dy-y)])
        slope=obj(num,G,left,right)
        if slope is None or not slope>0:return None
        curv=g*g*(w*dy-y*dw)/high(slope)**3
        if not 2*(m-1)*low(W)*curv>=1:return None
        # Directly subtract the thinning component from the integer
        # polynomial. Its coefficients at switches vanish before rounding.
        if moment is None:
            base=plus(times(j*h-2*s*j*(h-k),G),
                      [I(0),I(0),-s*k*(k-1)])
        else:
            base=plus(times(2*j*(h-a),G),
                      [I(0),I(0),2*j*a-j*h],
                      [I(0),-2*j*v*g,-2*j*v*g],
                      times(c11*g*g,[I(1),I(2),I(1)]))
        if not center_nonnegative(base,width):return None
        if moment is None:D0=(H0-h)/2
        checks=range(max(0,m*Y.lo//UNIT),min(m-1,m*Y.hi//UNIT)+1)
        if broad is not None and broad.integers(m,h,a,v,g,width,secondary,log):
            checks=()
        for ell in checks:
            if ell==j or ell==secondary:continue
            b=ell-j
            if moment is None:
                zero=b*(2*h-1+b-2*p)-s*(k-ell)*(k-ell-1)
                one=-2*b*(p+D0)
                two=j*h-2*b*D0-2*s*k*(ell+1-k)
                row=plus(mul([zero,one],GG),times(two,[I(0),I(0),*G]),
                         [I(0)]*4+[-s*k*(k-1)])
            else:
                row=plus(mul([b*(2*h-1+b-2*a),-2*b*v],GG),
                         [I(0),I(0),*base],times(-2*b*(v-a),[I(0),I(0),*G]))
            if not center_nonnegative(row,width):
                if log is not None:log.append(('integer failure',ell))
                return None
        if fine is not None:
            return fine.refine(m,G,A,C,H,N,Y,W,D,R,rat,left,right,log,Z0,Z1)
        return slice_bound(m,Y,D,m*R,rat,log)
    return None


def mix(d,h,m,k,p):
    """Solve t*D_m(k+(p-k)/t)=(p+D)^2*(m-h)/(m H0)."""
    j=h-1
    D=F(j*h,d-2*h+1)
    H0=h+2*D
    K=F(m-1,m)
    A=K*k*k-2*j*k+j*h
    B=(p+D)**2*F(m-h,m)/H0-2*(K*k-j)*(p-k)
    C=K*(p-k)**2
    delta=B**2-4*A*C
    if not (A>0 and delta>0):return None
    t=(B+delta.sqrt())/(2*A)
    if not (t>0 and t<1):return None
    return t


def anchor(d,n,b,z):
    """Rule out any second target above z for every budget >= n.

    The cap decreases as n increases. In the signed crossing, use
    the worst 2-1/n separately on the two sides and E=0.
    """
    if n<=(d+1)/(2*b):return False
    u=1/(2*b)
    for _ in range(4):
        a=n-d*u
        if a<=1/(2*b):return False
        u=upper(I(1/(4*b-1/a)))
    if u<=z:return True
    r=1/a-F(1,n)
    if 2*b*z-(2*b-1)*z*z>=1-b+I(b*r).sqrt():return True
    if u>=F(1,2):return False
    if dual(b,n,a,z,u,True):return True
    H=2-F(1,n)
    L=H*z-(H-1/b)*z*z+1-1/b
    if L<=0 or 4*(1-u)*L<r*(1-(3-2*u)*(1-2*u)):return False
    V=max((1-x)**2*q-(1-2*x)*x+(3-2*x)*(2-q)*x*x
          for x in (z,u) for q in (1,1/b))
    return L*L>r*V


def dual(b,n,a,z,u,tail=False):
    """Project a bounded exchange score on the two count errors."""
    if a+z>=n:return True
    H=F(2) if tail else 2-F(1,n)
    c=H-1/b
    if not (a>=2 and 0<z<=u<F(1,2) and c>0):return False
    L=2*z-c*z*z+1-1/b-2*z/(a+z)
    r=1/(a+z)-F(1,n)
    return L>0 and L*L>r*(1/b-4*a*z/(a+z))


class Guard(Geometry):
    def exchange(self,a,c,z):
        u=1/(4*self.lam-1/a)
        if u<=z or dual(self.lam,self.n,a,z,u):return 'dual'
        return super().exchange(a,c,z)


def values(d,n,n1,h):
    assert 2<=h<n and 2*h<=d and (n1 is None or n<=n1)
    a=F(0) if n1 is None else F(1,n1)
    b=F(1,n)
    # On the lower root X increases in 1/n, see section 8.1.
    X=I.raw(X_interval(d,h,a).lo,X_interval(d,h,b).hi)
    if not (X>h and X<d and 2*X>d+X*b and X>=d+1-n):return None
    g=1-2*h/(X+h)
    H=F(h*(d-1),d-2*h+1)
    p=(h+H*g)/2
    z=lower((1-g**2)/2)
    if not (p>h-1 and p<h and z>0):return None
    return X,g,p,z


def trial(d,n,n1,h,m,k,z=None,log=None):
    assert h<m<=min(d,n) and k in (h-1,h)
    vals=values(d,n,n1,h)
    if vals is None:return None
    X,g,p,cap=vals
    if z is not None:
        assert 0<z<=cap
        cap=z
    if not anchor(d,n,lower(X/d),cap):
        if n!=n1 or Guard(d,n,X).certify(cap)!='exchange':return None
    t=mix(d,h,m,k,p)
    if t is None:return None
    return curve(m,h,k,g,p,t,z,log,H0=F(h*(d-1),d-2*h+1))


HEAD=('d','lo','hi_empty_means_infinity','h','method','m','k','cap','q')


def baseline(path='finite_bridge_anchor.csv'):
    base={}
    for d,l,r in load_bands(path):base.setdefault(d,[]).append((l,r))
    return base


def complement(bands,start):
    for l,r in bands:
        if start<l:yield start,l-1
        if r is None:return
        start=max(start,r+1)
    yield start,None


def aggregate(data,base):
    out={d:list(ranges) for d,ranges in base.items()}
    for d,n,n1,*_ in data:out.setdefault(d,[]).append((n,n1))
    return [(d,n,n1) for d,rows in sorted(out.items()) for n,n1 in merge(rows)]


def valid(row):
    d,n,n1,h,tag,m,k,z,q=row
    if tag=='thin':
        return q is None and trial(d,n,n1,h,m,k,z) is not None
    assert tag=='rotate' and n==n1 and k is None
    X,g,p,cap=values(d,n,n,h)
    assert anchor(d,n,lower(X/d),z) or Guard(d,n,X).certify(z)=='exchange'
    return rotate(d,n,h,m,z,q) is not None


def verify(path,base):
    data=[]
    with Path(path).open(encoding='ascii') as f:
        rows=reader(f)
        assert tuple(next(rows))==HEAD
        for d,n,n1,h,tag,m,k,z,q in rows:
            row=(int(d),int(n),int(n1) if n1 else None,int(h),tag,int(m),
                 int(k) if k else None,F(z) if z else None,F(q) if q else None)
            d,n,n1=row[:3]
            if data:
                a,b,c=data[-1][:3]
                assert a<d or (a==d and c is not None and c<n)
            assert not any((n1 is None or l<=n1) and (r is None or r>=n)
                           for l,r in base.get(d,()))
            assert valid(row),row
            data.append(row)
    return data


def proposal(d,n,n1,h,extended=False):
    if h<8 or n<=h or d<2*h:return None
    vv=values(d,n,n1,h)
    if vv is None:return None
    X,g,p,cap=vv
    k=h if float(p)>h-.5 else h-1
    plain=anchor(d,n,lower(X/d),cap)
    if not plain:
        if n!=n1:return None
        G=Guard(d,n,X)
        plain=G.certify(cap)=='exchange'
    lim=min(n,d)
    ms=[min(2*h+j,lim) for j in (0,1,-1,2,4,7,10)]
    if plain:
        for m in dict.fromkeys(ms if extended else ms[:2]):
            t=mix(d,h,m,k,p)
            if t is None:continue
            l=curve(m,h,k,g,p,t,None,H0=F(h*(d-1),d-2*h+1))
            if l is not None:return d,n,n1,h,'thin',m,k,None,None
    if n!=n1 or not extended or n>2*h+3:return None
    G=Guard(d,n,X)
    lo=0
    hi=2047
    while hi-lo>1:
        mid=(hi+lo)//2
        if G.certify(F(mid,4096))=='exchange':hi=mid
        else:lo=mid
    z=F(hi,4096)
    if hi==2047:return None
    m=min(int(float(1+(d-1)/(1+X/n))),n,d)
    if z<=cap:
        for m1 in (m,m-1,m-2):
            if m1<=h:break
            t=mix(d,h,m1,k,p)
            if t is None:continue
            l=curve(m1,h,k,g,p,t,z,H0=F(h*(d-1),d-2*h+1))
            if l is not None:return d,n,n,h,'thin',m1,k,z,None
    for q in (F(1),F(1,2),F(2)):
        if rotate(d,n,h,m,z,q) is not None:return d,n,n,h,'rotate',m,None,z,q
    return None


def branch_intervals(d,n,n1):
    """Search hints only. Verification never assumes monotonicity of h."""
    top=n1 if n1 is not None else 1<<38
    while n<=top:
        h=choose(d,n)
        if h>=n or h<2:
            n+=1
            continue
        if choose(d,top)==h:
            yield n,n1,h
            break
        a,b=n,top
        while b-a>1:
            m=(a+b)//2
            if choose(d,m)==h:a=m
            else:b=m
        yield n,a,h
        n=b


def explore(d,n,n1,h,stats,level=0):
    if h<9:return
    one=n==n1
    ans=proposal(d,n,n1,h,one)
    if ans is not None:
        stats[ans[4]]+=1
        if n1 is None:stats['infinite']+=1
        else:stats['finite']+=n1-n+1
        yield ans
        return
    if one:
        stats['miss']+=1
        return
    if level>=22:return
    b=(n1 if n1 is not None else 1<<38)
    mid=max(n,min(b-1,2*n*b//(n+b)))
    if n>=(d+1)*.68 and b-n>3:
        # Do not enumerate a large interval of identical failures.
        # Only successful records will ever be claimed.
        if all(proposal(d,x,x,h,False) is None for x in (n,b,mid)):return
    yield from explore(d,n,mid,h,stats,level+1)
    yield from explore(d,mid+1,n1,h,stats,level+1)


def search(d0,d1,base):
    data=[]
    stats=Counter()
    for d in range(d0,d1+1):
        for n,n1 in complement(base.get(d,()),max(11,int(d**(2/3)))):
            for a,b,h in branch_intervals(d,n,n1):
                data.extend(explore(d,a,b,h,stats))
        if d%10==0 or d==d1:
            print('d',d,'records',len(data),dict(stats),flush=True)
    return data


def save(path,summary,data,base):
    data=sorted(data,key=lambda r:r[:2])
    ranges=aggregate(data,base)
    write_rows(path,HEAD,data)
    write_rows(summary,HEAD[:3],ranges)
    print('records',len(data),'bands',len(ranges),
          'infinite tails',sum(1 for d,l,r in ranges if r is None))


if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Do not use -O')
    a=sys.argv
    if a[1]=='cell':
        d,n,h,m,k=map(int,a[2:7])
        n1=(None if a[7]=='inf' else int(a[7])) if len(a)>7 else n
        log=[]
        z=F(a[8]) if len(a)>8 else None
        result=trial(d,n,n1,h,m,k,z,log)
        print('result',d,n,n1,h,m,k,z,result)
        for row in log:print(row)
    elif a[1]=='search':
        base=baseline()
        data=search(int(a[2]),int(a[3]),base)
        save(a[4],a[5],data,base)
    elif a[1]=='check':
        base=baseline()
        data=verify(a[2],base)
        assert aggregate(data,base)==load_bands(a[3])
        print('PASS disjoint rank-one intervals',len(data),
              'dimensions',len(set(r[0] for r in data)),
              'methods',dict(Counter(x[4] for x in data)),
              'infinite',sum(1 for r in data if r[2] is None),
              'finite cells',sum(r[2]-r[1]+1 for r in data if r[2] is not None))
    else:raise ValueError('cell, search or check')
