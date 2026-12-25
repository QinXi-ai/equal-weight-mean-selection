"""Conditional fixed-size laws for the switch between adjacent contacts.

Only the standard library and outward.py are used in the proof checker.
Search hints and estimates are immaterial.  Each accepted interval carries a
closed, outward-rounded proof for all the coordinates simultaneously.
"""
from csv import reader, writer
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from outward import I, UNIT
from finite_bridge_rows import check, cutoff, merge, report


def low(x):
    v=I(x).lo
    return I.raw(v,v)


def high(x):
    v=I(x).hi
    return I.raw(v,v)


def mag(x):
    x=I(x)
    return I.raw(max(-x.lo,x.hi),max(-x.lo,x.hi))


def peak(g,a):
    """Enclose every zero in (0,g) of the stationary cubic."""
    x=I.raw(0,g.hi)
    d=1-g
    for _ in range(24):
        # 2*x^2 - (1-4*d)*x -2*d*(1-d) - x^3/a = 0
        t=(1-4*d+(1+8*d+8*x**3/a).sqrt())/4
        x=I.raw(max(x.lo,t.lo),min(x.hi,t.hi))
    return x


def params(h,m,J):
    J=I(J)
    g=(J+(h-1)*(m-J)/(m-1))/m
    a=h*((m-h)*J**2+(h-1)*m)/((m-1)*m*m)
    return g,a


def contact_test(h,m,J):
    """All integer lower bounds for the variance at equal marginals."""
    assert m>=2*h-1 and h>=3 and J<=m
    g,a=params(h,m,J)
    if not (a>1 and g>0 and g<1 and J>h+1):return False
    # On the integer z=ell+1 the discriminant divided by 4*ell
    # equals (z-h)*Q(z).  Q' is negative up through h-1.
    if not (2*(h-1)+h<2*m*g+1):return False
    # At h+-1, Q increases in J. Clear denominators to preserve ties.
    def num(z,j):
        return ((m-1)*z*(z+h-1)-2*z*((m-h)*j+m*(h-1))
                +(m-h)*j*j+(h-1)*m)
    if num(h-1,F(J.lo,UNIT))<0 or num(h+1,F(J.hi,UNIT))>0:return False
    z=1+(m-1)*g
    return high(z)<=h+1 or z*(z+h-1-2*m*g)+m*m*a/h<=0


# Coefficient, allowable negative multiplier, and minimum K in
# TWO_CONTRASTS_ZH.md.  Complementing all the variables preserves the slice.
TABLE=((F(22,25),F(1,10),1),(F(43,50),F(1,4),20),
       (F(4,5),F(2,5),20),(F(18,25),F(1,2),12),
       (F(67,100),F(3,4),22),(F(3,5),1,20))


def absorb(m,T,D,lo,hi,tr,W,O,L,rad,norm,log=None,*,spread=None):
    """Test the contrasts, or move the positive covariance term to the means.

    W bounds sum(w_i^2/D_i_original), O bounds osc(w_i/D_i_original),
    L bounds D_current/D_original from below, rad=max |z_i|/D_i and
    norm^2=sum z_i^2/D_i.  T is a lower, D an upper bound.
    """
    for step in range(13):
        if not (T>0 and L>W and tr>F(10,7)):return None
        if spread is not None:
            # Positive definiteness on the slice implies strict positivity
            # of every Bernoulli variance, via the prescribed diagonal.
            lo=max(lo,I(0))
            hi=min(hi,I(1))
        elif not (lo>0 and hi<1):return None
        A=high(W/L)
        pos=high(O/(L*(1-A).sqrt()))
        neg=high(2*rad+pos*norm*(A/(1-A)).sqrt())
        x=low(I(F(7,10))-1/tr)
        # x^2(1/2-3x/4+x^2) increases for x>0.
        base=low(4*x*x*(F(1,2)-3*x/4+x*x))
        if log is not None:
            log.append(('absorb',step,T,D,lo,hi,tr,L,A,pos,neg,rad,norm))
        for a,e,K0 in TABLE:
            if pos*pos<=a*base and neg*neg*max(m//2,K0)<=a*e*base:
                return step
        q=high(D/T)
        b=low(1-2*q)
        if not b>0:return None
        E=max(high(1-2*lo),high(2*hi-1))
        # The constant part of 1-2p disappears against the zero sum of z.
        sig=min(high(hi-lo),E)
        if spread is None:
            bar=high((sig+2*q*E/b)*norm/T.sqrt())
            trace_loss=high(sig*(m*D).sqrt()*norm+D*norm**2)
        else:
            sig2=high(2*D.sqrt()*spread)
            bar=high((sig2/T+2*q*E/(b*T.sqrt()))*norm)
            trace_loss=high(sig2*norm+D*norm**2)
            spread=high(spread+D.sqrt()*norm)
        err=high((E*rad+q*bar)/b)
        if not (err<1 and bar<1):return None
        shift=high(D*rad)
        lo=low(lo-shift)
        hi=high(hi+shift)
        tr=low(tr-trace_loss)
        T=low(T*(1-bar))
        D=high(D*(1+err))
        L=low(L*(1-err))
        rad=high((err+bar)/((1-err)*T.sqrt()))
        norm=high(E*norm/(b*(T*(1-err)).sqrt()))
        if spread is not None and L>W:
            for _ in range(2):
                den=low(1-D/T-W/L)
                if den>0:D=min(D,high(1/(4*den)))
    return None


def core(h,m,J,log=None,*,extra_cap=False,refine=None):
    """Check the universal rank-one law and its conditional complement."""
    if not contact_test(h,m,J):return None
    g,a=params(h,m,J)
    d=1-g
    x=peak(g,a)
    if not (x>0 and x<g):return None
    z=x/(d+x)
    # Derivative of log R_peak w.r.t. J has the sign of m*a-h*J*x.
    if m*a>h*J*x or m*a<h*J*x:
        gg,aa=params(h,m,high(J) if m*a>h*J*x else low(J))
        xx=peak(gg,aa)
        R=high((gg-xx)*xx**2/((aa-xx**2)*(1-gg+xx)))
    else:
        R=high((g-x)*x**2/((a-x**2)*(d+x)))
    total=m*R
    if not total<1:return None
    if extra_cap:
        # One reduced coefficient with R_i<=1/(4m) and B*r_i<=g.
        if not max(high((m-1)*R+F(1,4*m)),high(F(1,4))) <= \
                (1+(1-g**2/a).sqrt())/2:return None
    # R_star-R(t)=(t-x)^2((1-R_star)*t+
    #                  a*R_star*d/x^2)/((a-t^2)*(d+t)).
    Rlo=low((g-x)*x**2/((a-x**2)*(d+x)))
    c0=low(a*Rlo/x**2)
    xlo=I(0)
    xhi=high(g)
    for _ in range(12):
        c=min(low(1-R),low(((1-R)*xlo+c0*d)/(xlo+d)))
        if not c>0:return None
        rhi=min(high(g),high(xhi/(low(d)+xhi)))
        f=low((1+(1-rhi**2/a).sqrt())/2)
        if total<=f:return -1
        M=high((a*(total-f)/c).sqrt())
        xlo=max(xlo,low(x-M))
        xhi=min(xhi,high(x+M))
        if refine:
            # All points below the maximum use the residual after paying
            # for the largest coordinate. Its linear gain is completed
            # against the quadratic loss from the stationary cubic.
            slope=high(g*d/(2*(d+x)**2*(1-g**2/a).sqrt()))
            fstar=low((1+(1-z**2/a).sqrt())/2)
            radicand=high((a*(total-fstar)+slope**2/(4*c))/c)
            if radicand<0:return -1
            xlo=max(xlo,low(x-radicand.sqrt()))
    if not (xlo>0 and xhi<g):return None
    # All coordinates not already covered by the rank-one criterion.
    y=(g-x)/(1-x**2/a)
    yl=low((g-xhi)/(1-xhi**2/a))
    yu=high((g-xlo)/(1-xlo**2/a))
    Ly=high(a/(a-g**2))
    dr=high(d/((d+x)*(d+xlo)))
    D=high(1/(4*(1-R)))
    Z=high(M*D.sqrt()*dr)
    t0=low(((a*f).sqrt()-Z)/z)
    t1=high(((a*total).sqrt()+Z)/z)
    if not t0>0:return None
    T0,T1=low(t0**2),high(t1**2)
    H=high((total+Z*(total/a).sqrt())/z)
    v0=low(T0*(1-total))
    v1=high(T1*(1-f+Z**2/a))
    if not (v0>0 and v1<F(1,2)):return None
    W=high(Z**2/(a*(1-total)+Z**2))
    osc=high(I(2).sqrt()*M*dr/(a*(1-total)).sqrt())
    q=high(D/T0)
    b=low(1-2*q)
    if not b>0:return None
    # Regression on the three integer layers.
    slack=high((F(1,512)+max(I(0),high(v1-F(1,4)))/8)*
               (2+2*v1/(F(3,4)-v1)))
    fac=high(1+slack/v0)
    W=high(W*fac)
    osc=high(osc*fac.sqrt())
    if refine:
        return refine(m,a,d,g,x,xlo,xhi,z,Z,M,yl,yu,y,Ly,D,T0,T1,
                      v0,v1,total,H,W,osc,fac,slack,log)
    A1=high(H*(M*dr+Z/t0)/v0)
    A2=high(H*Z/v0)
    B1=high(F(3,2)/T0+A1)
    B2=high((F(9,4)/T0+A2**2).sqrt())
    shift=high(D*B1)
    lo,hi=low(yl-shift),high(yu+shift)
    if not (lo>0 and hi<1):return None
    E=max(high(1-2*yl),high(2*yu-1))
    U=high(B1*E+D*B1**2)
    mean=high(F(3,2)*mag(1-2*y)+2*Ly*M*D.sqrt()*B2+D*B2**2)
    tr=low(T0-D*total-mean)
    # The map is coercive for the D-weighted norm, as shown in the note.
    # The weighted estimate uses Cauchy, not self-adjointness.
    C2=high((E*B2+D*B1*(F(3,2)/t0+A2))/b)
    bar=high(mean/T0+2*q*C2/t0)
    err=high((U+q*bar)/b)
    if not (bar<1 and err<1):return None
    T=low(T0*(1-bar))
    L=low(1-err)
    rad=high((err+bar)/(L*T.sqrt()))
    norm=high(C2/(T*L).sqrt())
    if log is not None:
        log.append(('root',h,m,J,a,g,x,R,M,yl,yu,T0,T1,v0,v1,W,osc,bar,err))
    return absorb(m,T,high(D*(1+err)),lo,hi,tr,W,osc,L,rad,norm,log)


def edge(H,i):
    """A rational search endpoint just inside the i-th change of core size."""
    if i==0:return F(0)
    q=1<<32
    u=H-1
    num=(u*u*(H+i)+u*i)*q*q
    v=isqrt(num//(H+i))
    return F(v-u*q-int(v*v*(H+i)==num),q)


def contact(H,h,e):
    return 2*H+e if h==H else 2*H-H*e/(H-1+e)


def find_cores(start,stop):
    from collections import Counter
    stats=Counter()
    out=[]
    for H in range(start,stop+1):
        for h in (H,H+1):
            misses=0
            for i in range(1,H+1):
                m=2*H+i
                a,b=sorted(contact(H,h,edge(H,z)) for z in (i-1,i))
                todo=[(a,b,0)]
                before=len(out)
                while todo:
                    l,r,depth=todo.pop()
                    result=core(h,m,I.span(l,r))
                    if result is not None:
                        out.append((h,m,l,r,result))
                        stats[result]+=1
                    elif depth<4:
                        mid=(l+r)/2
                        if depth==0 or core(h,m,I(mid)) is not None:
                            todo.extend([(mid,r,depth+1),(l,mid,depth+1)])
                misses=misses+1 if len(out)==before else 0
                if misses>=2:break
        if H%10==0:print('base',H,'proofs',len(out),dict(stats),flush=True)
    return out


def checked_cores(path):
    cores=[]
    with Path(path).open(encoding='ascii') as f:
        data=reader(f)
        assert next(data)==['h','m','J_low','J_high','splits']
        for sh,sm,sl,sr,ss in data:
            h,m,l,r,k=int(sh),int(sm),F(sl),F(sr),int(ss)
            assert 3<=h and 2*h-1<=m and h+1<l<=r<=m
            assert core(h,m,I.span(l,r))==k
            cores.append((h,m,l,r,k))
    print('PASS cores',len(cores),'max splits',max(r[-1] for r in cores),
          'h range',min(r[0] for r in cores),max(r[0] for r in cores),flush=True)
    return cores


def write_rows(path,header,values):
    with Path(path).open('x',encoding='ascii',newline='') as f:
        data=writer(f,lineterminator='\n')
        data.writerow(header)
        data.writerows(values)


def find_rows(start,stop,cores):
    by_h={}
    for index,(h,m,l,r,steps) in enumerate(cores):
        by_h.setdefault(h,[]).append((m,l,r,index))
    scope=[(h,min(z[1] for z in items),max(z[2] for z in items),
            min(z[0] for z in items),items) for h,items in by_h.items()]
    out=[]
    for d in range(start,stop+1):
        for h,x,y,L,items in scope:
            if d<max(2*h,L) or cutoff(d,h,x)>F(1,L):continue
            if cutoff(d,h,y)<=0:continue
            for m,l,r,index in items:
                if d<m:continue
                a,b=cutoff(d,h,l),cutoff(d,h,r)
                if b<=0 or a>F(1,m):continue
                lo=max(m,-((-1)//b))
                hi=(1//a) if a>0 else None
                if hi is not None and lo>hi:continue
                todo=[(lo,hi)]
                while todo:
                    lo,hi=todo.pop()
                    label,stop_here=check(d,h,m,lo,hi,core_window=(l,r))
                    if label in ('plain','signed'):
                        out.append((d,h,m,lo,hi,label,index))
                    elif not stop_here and lo!=hi:
                        if hi is None:
                            if lo>2**38:continue
                            mid=2*lo
                        else:
                            mid=max(lo,min(hi-1,2*lo*hi//(lo+hi)))
                        todo.extend([(mid+1,hi),(lo,mid)])
        if d%100==0:print('dimension',d,'certificates',len(out),flush=True)
    return out


def checked_rows(path,cores):
    out=[]
    with Path(path).open(encoding='ascii') as f:
        data=reader(f)
        assert next(data)==['d','h','m','lo','hi_empty_means_infinity','case','core_id']
        for sd,sh,sm,sl,sr,kind,si in data:
            d,h,m,lo,index=map(int,(sd,sh,sm,sl,si))
            hi=int(sr) if sr else None
            assert 0<=index<len(cores)
            h0,m0,l,r,steps=cores[index]
            assert (h,m)==(h0,m0) and kind in ('plain','signed')
            assert lo>=m and (hi is None or lo<=hi)
            assert check(d,h,m,lo,hi,core_window=(l,r))==(kind,True)
            out.append((d,h,m,lo,hi,kind))
    return out


def load_bands(path):
    with Path(path).open(encoding='ascii') as f:
        data=reader(f)
        next(data)
        return [(int(d),int(a),int(b) if b else None) for d,a,b in data]


def union(old,new):
    groups={}
    for d,l,r in old+new:groups.setdefault(d,[]).append((l,r))
    out=[(d,l,r) for d in sorted(groups) for l,r in merge(groups[d])]
    old_n=sum(1 for d,l,r in old if r is None)
    new_n=sum(1 for d,l,r in out if r is None)
    print('union with one-omission method',len(out),'bands','tails',new_n,
          'additional tails',new_n-old_n)
    for d in (68,76,77,79,88,91,100,103,150,200,300,500,700,1000):
        if d in groups:print('union',d,merge(groups[d]))
    return out


if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Do not use -O')
    if sys.argv[1]=='core':
        h,m=map(int,sys.argv[2:4])
        log=[]
        print('guard',core(h,m,I.span(F(sys.argv[4]),F(sys.argv[5])),log))
        for entry in log:print(entry)
    elif sys.argv[1]=='search-cores':
        data=find_cores(int(sys.argv[2]),int(sys.argv[3]))
        write_rows(sys.argv[4],('h','m','J_low','J_high','splits'),data)
        print('found',len(data),'cores')
    elif sys.argv[1]=='search':
        cores=checked_cores(sys.argv[4])
        data=find_rows(int(sys.argv[2]),int(sys.argv[3]),cores)
        write_rows(sys.argv[5],('d','h','m','lo','hi_empty_means_infinity',
                                'case','core_id'),data)
        bands=report([x[:6] for x in data],sys.argv[6])
        combined=union(load_bands('finite_bridge_bands.csv'),bands)
        write_rows(sys.argv[7],('d','lo','hi_empty_means_infinity'),combined)
    elif sys.argv[1]=='check':
        cores=checked_cores(sys.argv[2])
        bands=report(checked_rows(sys.argv[3],cores))
        assert bands==load_bands(sys.argv[4])
        combined=union(load_bands('finite_bridge_bands.csv'),bands)
        assert combined==load_bands(sys.argv[5])
        print('PASS switch bands and union')
    else:
        raise ValueError('core, search-cores, search or check')
