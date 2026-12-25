"""Find and recheck budget intervals by exact branch endpoints.

This only certifies the intervals printed.  In particular, a gap or a branch
that is not searched here says nothing about the original extremal problem.
"""
from fractions import Fraction as F
from collections import Counter
from csv import reader, writer
from math import isqrt
from pathlib import Path
from outward import I,UNIT


def cutoff(d,h,J):
    """1/n on the h branch at a prescribed contact parameter J."""
    j=h-1
    D=d-2*h+1
    p,q=J.numerator,J.denominator
    u,v=h*((d-h)*p+j*q),(d-h)*q+j*p
    return F((2*u-d*v)*D*h*v-j*(u-h*v)**2,D*h*u*v)


def budget_window(d,h,L):
    assert 4<=h and 2*h<=d and 2*h-1<=L<=2*h
    a,b=cutoff(d,h,L-1),cutoff(d,h,L)
    assert a<b<=F(1,h)
    if b<=0:return None
    lo=-((-1)//b)
    hi=(1//a) if a>0 else None
    return None if hi is not None and hi<lo else (lo,hi)


def X_interval(d,h,z):
    j=h-1
    D=d-2*h+1
    # z is an exact rational endpoint.  Bound the radical before dividing.
    s=z.denominator
    r=z.numerator
    A=h*(2*s*(d-h)-D*r)
    Q=h*D*(4*(d-h)*s*(s-h*r)+h*D*r*r)
    v=isqrt(Q*UNIT*UNIT)
    n=A*UNIT-v
    den=2*j*s
    return I.raw((n-int(v*v!=Q*UNIT*UNIT))//den,-((-n)//den))


def check(d,h,L,lo,hi,record=None,*,core_window=None,extra_cap=False):
    """Verify outer sufficient conditions given an already proved core.

    Without core_window, use only the original one-omission theorem.  The
    switch checker separately authenticates any enlarged core window.
    """
    a=F(0) if hi is None else F(1,hi)
    b=F(1,lo)
    assert a<=b<=F(1,h) and 2*h<=d
    if core_window is None:
        assert L in (2*h-1,2*h)
        left,right=F(L-1),F(L)
    else:
        left,right=core_window
        assert L>=2*h-1 and h+1<left<=right<=L<=d
    assert a>=cutoff(d,h,left) and b<=cutoff(d,h,right)
    z=I.span(a,b)
    X=I.raw(X_interval(d,h,a).lo,X_interval(d,h,b).hi)
    t=X*z
    dim=d+t
    beta=t/d
    lam=X/d
    u=1-beta
    eta=1-lam
    k=1+(d-1)/(1+t)
    # The endpoint restriction on J is exact, including ties.
    J=((d-h)*X-(h-1)*h)/(h*(d-h)-(h-1)*X)
    J=I.raw(max(J.lo,I(left).lo),min(J.hi,I(right).hi))
    if not (lam<1 and 2*lam>1+beta and k>=L):
        return ('core', k<L)
    theta=eta/u
    if not (theta<F(1,2) and d*z*theta<1):
        return ('water',d*z*theta>1)
    cap=1/theta-(d-1)*z
    easy=(2*lam>=(d+1)*z and 4*lam*(1-z)>=1+(d-1)*z)
    sharp=(cap>=1+z and 4*(1-2*z)*cap*(cap-1-z)>=(1-3*z)**2)
    if not (easy or sharp):
        bad=(2*lam<(d+1)*z or 4*lam*(1-z)<1+(d-1)*z)
        return ('split',bad and cap<1+z)
    w=theta/(1+((1-2*theta)*(1-d*z*theta)).sqrt())
    T=2*w*(1-w)
    if not (T<F(1,2) and 2*d*z*w*w<1):return ('water',False)
    diff=z*(d*u*w*w/(1-2*d*z*w*w)-lam)
    if diff<=0:return ('plain',True)
    A=I.raw(max(0,diff.lo),diff.hi)*T/lam
    B2=h*((L-h)*J**2+(h-1)*L)/((L-1)*L*L)
    g=(J+(h-1)*(L-J)/(L-1))/L
    G0=dim-X
    R=h*J
    ell=(1+t)*T+(X+R)*A/k
    m=(1+t)*T+A*(X/k-R*(k-L)/(L*k))
    if not (G0/k>=1-g and m>=1-g and (1-m)*(m+g-1)>=B2*A):
        if extra_cap:
            # The caller proves the one-small-R bound for this whole core.
            if not (m>0 and m<1 and B2*A<=g*m*(1-m)
                    and (4*L-1)*B2*A**2<=m*(1-m)):
                bad=diff>0 and (1-m)*(m+g-1)<B2*A
                return ('front',bad and (B2*A>g*m*(1-m)
                              or (4*L-1)*B2*A**2>m*(1-m)))
        else:return ('front',diff>0 and (1-m)*(m+g-1)<B2*A)
    low=k.lo//UNIT
    if low<=L:return ('floor',k<L+1 and diff>0)
    f=I.raw(0,min(UNIT,k.hi-low*UNIT))
    fac=1+f/(2*(low-L))
    if not (ell*fac<=1 and G0/low*fac<=1):
        return ('last',diff>0 and ell>1)
    if record is not None:record.append((X,J,k,theta,w,T,cap,A,B2,g,m,ell))
    return ('signed',True)


def certify(d,h,L,stats,rows):
    win=budget_window(d,h,L)
    if not win:return
    todo=[win]
    while todo:
        lo,hi=todo.pop()
        label,stop=check(d,h,L,lo,hi)
        stats[label]+=1
        if label in ('signed','plain'):
            rows.append((d,h,L,lo,hi,label))
            continue
        if stop or lo==hi:continue
        if hi is None:
            if lo>2**38:continue
            mid=2*lo
        else:
            mid=2*lo*hi//(lo+hi)
            mid=max(lo,min(hi-1,mid))
        todo.extend([(mid+1,hi),(lo,mid)])


def merge(intervals):
    out=[]
    for lo,hi in sorted(intervals,key=lambda row:row[0]):
        if not out or (out[-1][1] is not None and out[-1][1]+1<lo):
            out.append((lo,hi))
        else:
            l,r=out[-1]
            out[-1]=(l,None if hi is None or r is None else max(r,hi))
    return out


def report(rows,summary=None):
    groups={}
    for d,h,L,lo,hi,kind in rows:
        groups.setdefault(d,[]).append((lo,hi))
    nrows=nbands=tails=finite=0
    compact=[]
    for d in sorted(groups):
        nrows+=1
        bands=merge(groups[d])
        for lo,hi in bands:
            nbands+=1
            if hi is None:tails+=1
            else:finite+=hi-lo+1
            compact.append((d,lo,hi))
        if d<=45 or d in (50,60,80,100,150,200,300,400,500,700,1000):
            print('row',d,bands)
    if summary is not None:
        with Path(summary).open('x',encoding='ascii',newline='') as stream:
            out=writer(stream,lineterminator='\n')
            out.writerow(('d','n_first','n_last_blank_means_infinity'))
            out.writerows(compact)
    print('PASS budget certificates',len(rows),'rows',nrows,'merged bands',
          nbands,'unbounded bands',tails,'other cells',finite)
    return compact


def search(begin,end,dest,summary):
    stats=Counter()
    rows=[]
    for d in range(begin,end+1):
        for h in range(4,d//2+1):
            # k0>=L implies n>=L. At J=L-1, retry the other L at a tie.
            if cutoff(d,h,2*h-2)>F(1,2*h-1):continue
            for L in (2*h-1,2*h):certify(d,h,L,stats,rows)
        if d%100==0:print('progress',d,len(rows),dict(stats),flush=True)
    if dest:
        with Path(dest).open('x',encoding='ascii',newline='') as stream:
            out=writer(stream,lineterminator='\n')
            out.writerow(('d','h','L','lo','hi_empty_means_infinity','case'))
            out.writerows(rows)
    return report(rows,summary)


def replay(src,summary=None):
    rows=[]
    with Path(src).open(encoding='ascii') as stream:
        data=reader(stream)
        next(data)
        for d,h,L,a,b,kind in data:
            d,h,L,a=map(int,(d,h,L,a))
            b=int(b) if b else None
            assert kind in ('plain','signed') and d>=2*h and h>=4
            assert L in (2*h-1,2*h) and a>=h and (b is None or a<=b)
            assert check(d,h,L,a,b)==(kind,True)
            rows.append((d,h,L,a,b,kind))
    compact=report(rows)
    if summary:
        with Path(summary).open(encoding='ascii') as stream:
            data=reader(stream)
            next(data)
            assert compact==[(int(d),int(a),int(b) if b else None)
                             for d,a,b in data]
        print('PASS exact merged list',summary)


if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Do not use -O')
    if sys.argv[1]=='search':
        paths=sys.argv[4:]+[None,None]
        search(int(sys.argv[2]),int(sys.argv[3]),*paths[:2])
    elif sys.argv[1]=='check':replay(*sys.argv[2:])
    else:raise ValueError('search or check')
