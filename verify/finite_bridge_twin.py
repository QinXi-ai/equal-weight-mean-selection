"""Two exact adjacent contacts in the sparse omission component."""
from fractions import Fraction as F
from finite_bridge_thin import (I, UNIT, lower, high, low, Guard, values, anchor,
        curve, plus, times, mul, fraction, proves, value, choose, baseline,
        complement, branch_intervals, aggregate, write_rows, load_bands, reader,
        Path, Counter)


def bracket(f,lo,hi,iterations=58):
    lo=low(I(lo))
    hi=high(I(hi))
    if not (f(lo)<0 and f(hi)>0):return None
    for _ in range(iterations):
        mid=low((lo+hi)/2)
        v=f(mid)
        if v<0:lo=mid
        elif v>0:hi=mid
        else:
            x,y=lo,hi
            for _ in range(iterations):
                x0=low((lo+y)/2)
                x1=high((x+hi)/2)
                if f(x0)<0:lo=x0
                else:y=x0
                if f(x1)>0:hi=x1
                else:x=x1
            break
    return I.raw(lo.lo,hi.hi)


def determinant(m,h,a,v,c):
    j=h-1
    D=F(m-1,m)*(a-F(j*m,m-1))**2+F(j*(m-h),m-1)
    return D*c-F(j*(m-h),m)*v*v


def sparse_moments(X,H,log=None):
    """Subscript H denotes the smaller of the two adjacent contacts."""
    j=H-1
    m=H+1
    g=1-2*H/(X+H)
    d=(1+g)/(2*m)
    u=d/(1-d)
    if not (g>0 and g<1 and 0<u and u<g):return None
    # Insist on Y+W=L_upper. Its value is 1-delta and its derivative
    # at the lower contact is P1. The two remaining equations are linear.
    delta=d*d/g
    P1=2*d*(1-d)/g-(1-g)*d*d/g**2
    D=1-H*delta
    if not D>0:return None
    a=H-H*delta*(2-m*delta)/(2*D)
    w=1-delta-a/m
    v=m*H*P1*w/D
    # Use the determinant identity for the last entry.
    Dm=F(m-1,m)*(a-F(j*m,m-1))**2+F(j,m-1)
    c=F(j,m)*v*v/Dm
    if log is not None:log.append(('sparse',H,g,u,d,a,v,c))
    if not (a>j and a<H and c>0 and v>0 and w>0):return None
    return g,u,a,v,c


def sparse(H,g,u1,a,v,c,z,log=None,*,refresh=False,broad=False):
    """Prove the sparse omission inequalities on 0 <= x <= z."""
    m=H+1
    j=H-1
    y=a/m
    y1=v/m
    w=(((y-F(j,H))**2)+F(j,m*H*H)).sqrt()
    w1=(y-F(j,H))*y1/w
    l=I(-1)
    r=high(2*z/(1-g)-1)
    G=[g,g-1]
    U=[I(1),I(1)]
    A=[g*y,g*y1-y]
    C=[g*w,g*w1-w]
    if not (u1<r and value(G,r)>0):return False
    # At the upper contact Y+W=L_upper identically, so q-W is nonnegative.
    if not (value(C,l)>0 and value(C,u1)>0 and
            value(G,u1)>(1+u1)*value(A,u1)):return False
    if not refresh and not value(C,r)>0:return False
    if not proves(plus(A,times(2-m,C)),l,r):return False
    Y=mul(U,A)
    W=mul(U,C)
    Q=plus(G,times(-1,Y))
    upper=plus(Q,W)
    if broad:
        sq=times(1/(1+u1)**2,mul([-u1,I(1)],[-u1,I(1)]))
        upper=plus(sq,times(2,W))
    if refresh and not value(C,r)>0:
        # For W < 0 substitute the upper-contact variable, then use an
        # independent binary channel of negative slope W/W_upper.
        if not 2*z<=1-(1-(1+u1)*(1-g))**2:return False
        if not proves(plus(times(value(A,u1),W),times(value(C,u1),Q)),l,r):
            return False
    # A lower bound on q+W. It is checked before use.
    for delta in (F(3,2),F(8,5),F(7,4),F(2),F(5,2),F(3),F(4)):
        fm=low(F(2,m)*(1-delta/(H*H)))
        chk=plus(upper,times(-fm,G))
        if broad:
            d=(1+g)/(2*m)
            chk=[d*d+(2*w-fm)*g,-2*d*(1-d)+2*g*w1+(2*w-fm)*(g-1),
                 (1-d)**2+2*(g*w1-w)]
        if proves(chk,l,r,22):break
    else:return False
    b=j*v
    eps=b*b/c-2*j*a+j*H
    if broad:eps=j*H*(H-a)**2
    if not eps>=0:return False
    B=plus(times(2*(m-1)*j*(H-a),G),
           [I(0),I(0),-(m-1)*eps])
    pen=times(-c,mul([g,g-b/c],[g,g-b/c]))
    mid=plus(B,pen)
    # When H is small, use the positive coordinates to pay for the
    # squared loss on the negative ones, retaining the squared sum.
    if H<=6:
        if not b>c:return False
        mid_left=plus(B,times(F(m-1,m),pen))
        mid_right=plus(B,times(2,pen))
    else:
        mid_left=mid_right=mid
    # Exterior labels can be removed one at a time in the inequality
    # Pr(no omission) >= 0 by keeping their pair terms with the others.
    def exterior(lo,hi,depth=7):
        if lo>=hi:return True
        yi=fraction(Y,G,lo,hi)
        eta=fraction(C,A,lo,hi)
        if yi is None or eta is None or not high(yi)>0:return False
        lam=low((m-2)*fm/(2*high(yi)))
        # q-W is a known square. Retain it instead of subtracting
        # two nearly equal quantities at the second contact.
        sq=times(1/(1+u1)**2,mul([-u1,I(1)],[-u1,I(1)]))
        check=plus(times(I(F(1,m-1)),G),times(lam-1,sq),
                   times(-1-high(eta),W))
        if broad:
            e=1+high(eta)
            p=F(1,m-1)-e*w
            check=plus(times(lam-1,sq),
                       [g*p,(g-1)*p-e*g*w1,e*(w-g*w1)])
        if proves(check,l,r,21):return True
        if depth==0:return False
        a=low((lo+hi)/2)
        return exterior(lo,a,depth-1) and exterior(a,hi,depth-1)
    if log is not None:log.append(('sparse-check',m,z,r,fm,eps))
    for a0 in (F(7,20),F(17,50),F(33,100),F(8,25),F(31,100),F(3,10),F(29,100),F(7,25),F(27,100),F(13,50),F(1,4),F(9,40),F(1,5),F(9,50),F(1,6),F(3,20),F(2,15),F(1,8),F(1,9),F(1,10)):
        if not proves(mid_left,I(-a0),I(0)):continue
        if not exterior(l,I(-a0)):return False
        break
    else:return False
    for a1 in (F(1,2),F(9,20),F(2,5),F(3,8),F(1,3),F(1,4),F(1,5),F(1,6),F(3,20),F(1,8)):
        if not proves(mid_right,I(0),I(a1)):continue
        if not exterior(I(a1),r):return False
        if log is not None:log.append(('sparse-pass',a0,a1))
        return True
    return False


def positive_law(d,h,m,p,pn,vn,cn,log=None,*,center=False):
    j=h-1
    D=F(j*h,d-2*h+1)
    v=p+D
    c=j*(h+2*D)
    def moments(s):
        if center:
            t=s/(1-s)
            return p+t*(p-pn),v+t*(v-vn),c+t*(c-cn)
        return (p-s*pn)/(1-s),(v-s*vn)/(1-s),(c-s*cn)/(1-s)
    def det(s):
        # Determinant of the candidate curve.
        return determinant(m,h,*moments(s))
    s=bracket(lambda x:-det(x),0,F(1,8))
    if s is None:return None
    a,b,cc=moments(s)
    if not (0<s and s<1 and j<a and a<h and cc>0):return None
    if log is not None:log.append(('second',m,s,a,b,cc))
    return s,a,b,cc


def secondary_contact(d,h,H,X,s,gs,ao,vo,co,z):
    """Certify the competing integer inequality before interval evaluation."""
    assert H in (h-1,h)
    L=H if H==h-1 else H+1
    ell=L-1
    # Compare two squares by a monotone ratio of X-h and X-L.
    # The endpoint is a fixed dyadic. Compare the two integer contacts
    # as exact fractions, including equality at a rational switch.
    x=F(X.hi if L>h else X.lo,UNIT)
    if not x>L:return False
    c=F((d-1-2*ell)*(h-1),h*(d-2*h+1))
    if not c*(x-h)**2>=F(ell,L)*(x-L)**2:return False
    if H==h:return 2*s<=1
    # At the lower contact the sparse polynomial is a squared
    # displacement times a quadratic (in its own u coordinate).
    G=[gs,gs-1]
    j=H-1
    row=plus(times(2*j*(H-ao),G),[I(0),I(0),2*j*ao-j*H],
             [I(0),-2*j*vo*gs,-2*j*vo*gs],
             times(co*gs*gs,[I(1),I(2),I(1)]))
    guard=plus(times(ell*L,G),times(-s,row))
    return proves(guard,I(-1),high(2*z/(1-gs)-1))


def trial(d,n,h,H,m,z=None,log=None,*,end=0,fine=None,guard=None,broad=None):
    assert H in (h-1,h) and H>=3 and h<m<=min(n,d)
    if end==0:end=n
    vv=values(d,n,end,h)
    if vv is None:return None
    X,g,p,cap=vv
    left=sparse_moments(X,H,log)
    if left is None:return None
    gs,u1,an,vn,cn=left
    if z is None:z=lower((1-gs**2)/2)
    if not (0<z<F(1,2)):return None
    if not anchor(d,n,lower(X/d),z):
        if broad is not None:
            if not broad.geometry(d,n,end,X,z):return None
        elif guard is not None:
            if end is None or not all(guard(d,i,X).certify(z)=='exchange'
                                      for i in range(n,end+1)):return None
        elif n!=end or Guard(d,n,X).certify(z)!='exchange':return None
    if not sparse(H,gs,u1,an,vn,cn,z,log,refresh=fine is not None,
                  broad=broad is not None):return None
    ao,vo,co=an,vn,cn
    if H==h-1:
        G=gs+(gs-1)*u1
        L=1-u1*u1/G
        dL=-2*u1/G+(gs-1)*u1*u1/G**2
        # In the new basis the upper contact is now primary. Since the
        # number of candidates equals h, the rank condition forces c=0.
        an,vn=an*L+vn*(1+u1-L),(1+u1)*(vn+(an-vn)*dL)
        if not an<h:return None
        cn=I(0)
    second=positive_law(d,h,m,p,an,vn,cn,log,center=fine is not None or broad is not None)
    if second is None:return None
    s,*moment=second
    if not secondary_contact(d,h,H,X,s,gs,ao,vo,co,z):return None
    ell=H if H==h else H-1
    return curve(m,h,None,g,p,I(1),z,log,moment=moment,secondary=ell,fine=fine,broad=broad)


HEAD=('d','lo','hi_empty_means_infinity','h','lower_contact','m','cap')


def verify(path,base):
    data=[]
    with Path(path).open(encoding='ascii') as f:
        rows=reader(f)
        assert tuple(next(rows))==HEAD
        for d,n,n1,h,H,m,z in rows:
            d,n,h,H,m=map(int,(d,n,h,H,m))
            n1=int(n1) if n1 else None
            z=F(z) if z else None
            if data:
                a,b,c=data[-1][:3]
                assert a<d or (a==d and c is not None and c<n)
            assert not any((n1 is None or l<=n1) and (r is None or r>=n)
                           for l,r in base.get(d,()))
            assert trial(d,n,h,H,m,z,end=n1) is not None,(d,n,n1,h,H,m,z)
            data.append((d,n,n1,h,H,m,z))
    return data


def proposal(d,n,n1,h):
    if h<8 or n<=h or d<2*h:return None
    vv=values(d,n,n1,h)
    if vv is None:return None
    X,g,p,cap=vv
    H=h if float(p)>h-.5 else h-1
    lim=min(n,d)
    ms=[min(2*H+i,lim) for i in (0,1,2,-1,3,4,5)]
    for m in dict.fromkeys(ms):
        if m<=h:continue
        log=[]
        y=trial(d,n,h,H,m,None,log,end=n1)
        if y is not None:return d,n,n1,h,H,m,None
        if len(log)<3:break
        if n1!=n and len(log)>4:break
    return None


def explore(d,n,n1,h,stats,level=0):
    if h<9:return
    if n1 is None and n>2**37:return
    ans=proposal(d,n,n1,h)
    if ans is not None:
        stats['lower' if ans[4]==h else 'upper']+=1
        if n1 is None:stats['infinite']+=1
        else:stats['finite']+=n1-n+1
        yield ans
        return
    if n==n1:
        stats['miss']+=1
        return
    if level>=21:return
    b=(n1 if n1 is not None else 1<<38)
    mid=max(n,min(b-1,2*n*b//(n+b)))
    if b-n>6:
        if all(proposal(d,x,x,h) is None for x in (n,b,mid)):return
    yield from explore(d,n,mid,h,stats,level+1)
    yield from explore(d,mid+1,n1,h,stats,level+1)


def search(d0,d1,base):
    stats=Counter()
    data=[]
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
        d,n=map(int,a[2:4])
        h=choose(d,n)
        H=int(a[4]) if len(a)>4 else h
        m=int(a[5]) if len(a)>5 else 2*h
        z=F(a[6]) if len(a)>6 else None
        log=[]
        result=trial(d,n,h,H,m,z,log)
        print('result',d,n,h,H,m,z,result)
        for r in log:print(*r)
    elif a[1]=='search':
        base=baseline(a[4])
        data=search(int(a[2]),int(a[3]),base)
        save(a[5],a[6],data,base)
    elif a[1]=='check':
        base=baseline(a[2])
        data=verify(a[3],base)
        assert aggregate(data,base)==load_bands(a[4])
        print('PASS disjoint twin-contact intervals',len(data),
              'dimensions',len(set(r[0] for r in data)),
              'infinite',sum(1 for r in data if r[2] is None),
              'finite cells',sum(r[2]-r[1]+1 for r in data if r[2] is not None))
    else:raise ValueError('cell, search or check')
