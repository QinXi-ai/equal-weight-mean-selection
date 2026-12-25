"""Sharper switch certificates, using signed coordinate intervals."""
from csv import reader
from fractions import Fraction as F
from pathlib import Path
from outward import I, UNIT
from finite_bridge_rows import check,cutoff,report,merge
from finite_bridge_switch import (
    absorb,contact,core,edge,high,load_bands,low,mag,union,write_rows)


def refine(m,a,d,g,x,xlo,xhi,z,Z,M,yl,yu,y,Ly,D,T0,T1,
           v0,v1,total,H,W,osc,fac,slack,log,parts=10):
    """Keep the sign of the total shift and the location on the curve.

    The coordinate boxes have no combinatorial cost.  They are all tested
    against the same aggregate upper bounds, irrespective of multiplicities.
    """
    q=high(D/T0)
    b=low(1-2*q)
    t0=low(T0.sqrt())
    t1=high(T1.sqrt())
    dmax=max(high(xhi/(d+xhi)-z),high(z-xlo/(d+xlo)))
    A1=high(H*(dmax+Z/t0)/v0)
    A2=high(H*Z/v0)
    B1=high(F(3,2)/T0+A1)
    B2=high((F(9,4)/T0+A2**2).sqrt())
    E=max(high(1-2*yl),high(2*yu-1))
    C1=high(F(3,2)*mag(1-2*y)+2*Ly*M*D.sqrt()*B2+D*B2**2)
    tr=low(T0-D*total-C1)
    C2=high((E*B2+D*B1*(F(3,2)/t0+A2))/b)
    bar=high(C1/T0+2*q*C2/t0)
    if not (bar<1 and tr>F(10,7)):return None
    T=low(T0*(1-bar))
    spread=high(Ly*M+D.sqrt()*B2)
    avg=I.span(z-Z/t0,z+Z/t0)
    # H0 is the lower bound on S/B, complementary to H from the guard.
    H0=low((1-v1/T0-Z*(total/a).sqrt())/z)
    if not H0>0:return None
    rfac=I.span(H0/v1,H/v0)
    inv_T=I.span(1/T1,1/T0)
    V=I.span(v0,v1)
    extra=I.span(0,slack)
    rscale=high((fac/(a*(1-total))).sqrt())
    cases=[]
    for i in range(parts):
        X=I.span(xlo+(xhi-xlo)*i/parts,xlo+(xhi-xlo)*(i+1)/parts)
        # Both functions are monotone; avoid evaluating the denominator
        # at the wrong end when m is small.
        xx,XX=low(X),high(X)
        p=I.span((g-XX)/(1-XX**2/a),(g-xx)/(1-xx**2/a))
        u=I.span(xx/(d+xx),XX/(d+XX))
        E0=1-2*p
        Di=p*(d+X)
        Di=I.raw(Di.lo,min(Di.hi,D.hi))
        r=u-avg
        A=-rfac*r
        # zeta has the sign of delta and |delta|/|zeta| is in [1/2,3/2].
        B=I.span(min(I(0),low(F(1,2)/T1+A)),
                 max(I(0),high(F(3,2)/T0+A)))
        cases.append((p,Di,E0,r,A,B))
    results=[]
    for sign in (-1,1):
        lower=I(1)
        upper=I(0)
        dcap=I(0)
        floor=I(1)
        rad=I(0)
        plus=minus=I(0)
        for p,Di,E0,r,A,B in cases:
            bb=sign*B
            pn=p+Di*bb
            lower=min(lower,low(pn))
            upper=max(upper,high(pn))
            # Concavity in bb for the lower endpoint.
            left=low(bb)
            right=high(bb)
            cmin=min(low(E0*left-Di*left**2),low(E0*right-Di*right**2))
            cmax=min(high(E0*bb),high(E0**2/(4*Di)))
            # E(delta*zeta)=V. Complete the square before interval
            # evaluation so that the 2 V A/T term is retained.
            G=I.span(cmin,cmax)+Di*(V*(inv_T+A)**2+extra*A**2)
            Q=Di/I.span(T0,T1)
            chi=(G+I.span(-bar,bar)*Q)/(1-2*Q)
            if not 1+chi>0:return None
            # The map (chi-bar)/(1+chi) increases in chi.
            r0=high((bar-low(chi))/(1+low(chi)))
            r1=high((bar+high(chi))/(1+high(chi)))
            rad=max(rad,r0,r1)
            floor=min(floor,low(1+chi))
            dcap=max(dcap,high(Di*(1+chi)))
            ratio=r/(1+chi)
            plus=max(plus,high(ratio))
            minus=max(minus,high(-ratio))
        newW=high(W/floor)
        newO=min(high(osc/floor),high((plus+minus)*rscale))
        newrad=high(rad/T.sqrt())
        norm=high(C2/(T*floor).sqrt())
        if log is not None:
            log.append(('refined',m,sign,xlo,xhi,T,lower,upper,bar,floor,
                        newW,newO,newrad,norm))
        step=absorb(m,T,dcap,lower,upper,tr,newW,newO,I(1),newrad,norm,
                    log,spread=spread)
        if step is None:return None
        results.append(step)
    return max(results)


def extended_core(h,m,l,r,mode='fine',log=None):
    return core(h,m,I.span(l,r),log,extra_cap=True,
                refine=refine if mode=='fine' else None)


def old_cores():
    with Path('finite_bridge_switch_cores.csv').open(encoding='ascii') as f:
        rows=reader(f)
        next(rows)
        for h,m,l,r,k in rows:
            yield int(h),int(m),F(l),F(r),'basic',int(k)


def find_cores(start,stop):
    old={}
    for h,m,l,r,_,_ in old_cores():
        H=h if l>=2*h else h-1
        old[H,h]=max(old.get((H,h),0),m-2*H)
    out=[]
    for H in range(start,stop+1):
        for h in (H,H+1):
            cut=max(0,old.get((H,h),0)-1)
            misses=0
            i=cut+1
            while i<=2*H and misses<3:
                m=2*H+i
                before=len(out)
                x,y=sorted(contact(H,h,edge(H,z)) for z in (cut,i))
                boxes=[(x,y,0)]
                while boxes:
                    l,r,depth=boxes.pop()
                    step=extended_core(h,m,l,r)
                    if step is not None:
                        out.append((h,m,l,r,'fine',step))
                    elif depth<3:
                        mid=(l+r)/2
                        if depth==0 or extended_core(h,m,mid,mid) is not None:
                            boxes.extend([(mid,r,depth+1),(l,mid,depth+1)])
                misses=misses+1 if len(out)==before else 0
                cut=i
                i+=1 if H<20 or misses else max(1,H//16)
        if H%10==0:print('base',H,'extra proofs',len(out),flush=True)
    return out


def read_cores(path,verify):
    out=[]
    with Path(path).open(encoding='ascii') as f:
        data=reader(f)
        assert next(data)==['h','m','left','right','mode','level']
        for sh,sm,sl,sr,mode,sk in data:
            h,m,l,r,k=int(sh),int(sm),F(sl),F(sr),int(sk)
            assert mode in ('fine','basic')
            assert 3<=h and 2*h-1<=m and h+1<l<=r<=m
            if verify:assert extended_core(h,m,l,r,mode)==k
            out.append((h,m,l,r,mode,k))
    if verify:print('PASS extra cores',len(out),'max splits',
                    max(x[-1] for x in out),flush=True)
    return out


def gaps(l,r,done):
    for a,b in done:
        if b is not None and b<l:continue
        if r is not None and a>r:break
        if a>l:yield l,a-1
        if b is None:return
        l=b+1
        if r is not None and l>r:return
    yield l,r


def collect(start,stop,cores):
    base={}
    for d,l,r in load_bands('finite_bridge_union.csv'):
        base.setdefault(d,[]).append((l,r))
    by_h={}
    for record in cores:by_h.setdefault(record[0],[]).append(record)
    items=[(h,min(x[2] for x in values),max(x[3] for x in values),
            min(x[1] for x in values),values) for h,values in by_h.items()]
    out=[]
    used={}
    for d in range(start,stop+1):
        done=list(base.get(d,[]))
        for h,x,y,L,values in items:
            if d<max(2*h,L) or cutoff(d,h,x)>F(1,L):continue
            if cutoff(d,h,y)<=0:continue
            for record in values:
                _,m,l,r,mode,k=record
                if d<m:continue
                a,b=cutoff(d,h,l),cutoff(d,h,r)
                if b<=0 or a>F(1,m):continue
                lo=max(m,-((-1)//b))
                hi=(1//a) if a>0 else None
                if hi is not None and lo>hi:continue
                todo=list(gaps(lo,hi,done))
                while todo:
                    lo,hi=todo.pop()
                    result,finished=check(d,h,m,lo,hi,core_window=(l,r),
                                          extra_cap=True)
                    if result in ('plain','signed'):
                        if record not in used:
                            assert extended_core(h,m,l,r,mode)==k
                            used[record]=len(used)
                        index=used[record]
                        out.append((d,h,m,lo,hi,result,index))
                        done=merge(done+[(lo,hi)])
                    elif not finished and lo!=hi:
                        if hi is None:
                            if lo>2**35:continue
                            mid=2*lo
                        else:
                            mid=max(lo,min(hi-1,2*lo*hi//(lo+hi)))
                        todo.extend([(mid+1,hi),(lo,mid)])
        if d%100==0:print('dimension',d,'new records',len(out),
                            'unique cores',len(used),flush=True)
    return out,list(used)


def verify(path,cores):
    out=[]
    base={}
    for d,l,r in load_bands('finite_bridge_union.csv'):
        base.setdefault(d,[]).append((l,r))
    with Path(path).open(encoding='ascii') as f:
        data=reader(f)
        assert next(data)==['d','h','m','lo','hi','case','core']
        for sd,sh,sm,sl,sr,kind,si in data:
            d,h,m,lo,index=map(int,(sd,sh,sm,sl,si))
            hi=int(sr) if sr else None
            assert 0<=index<len(cores)
            h0,m0,l,r,_,_=cores[index]
            assert (h,m)==(h0,m0) and kind in ('plain','signed')
            assert lo>=m and (hi is None or lo<=hi)
            assert check(d,h,m,lo,hi,core_window=(l,r),extra_cap=True)==(kind,True)
            done=base.get(d,[])
            assert list(gaps(lo,hi,done))==[(lo,hi)]
            base[d]=merge(done+[(lo,hi)])
            out.append((d,h,m,lo,hi,kind))
    return out


HEADER=('h','m','left','right','mode','level')


if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Do not use -O')
    if sys.argv[1]=='core':
        log=[]
        h,m=map(int,sys.argv[2:4])
        print('guard',extended_core(h,m,F(sys.argv[4]),F(sys.argv[5]),log=log))
        for entry in log:print(entry)
    elif sys.argv[1]=='search-cores':
        data=find_cores(int(sys.argv[2]),int(sys.argv[3]))
        write_rows(sys.argv[4],HEADER,data)
        print('extra core candidates',len(data))
    elif sys.argv[1]=='search':
        cores=read_cores(sys.argv[4],False)+list(old_cores())
        data,used=collect(int(sys.argv[2]),int(sys.argv[3]),cores)
        write_rows(sys.argv[5],HEADER,used)
        write_rows(sys.argv[6],('d','h','m','lo','hi','case','core'),data)
        bands=report([x[:6] for x in data],sys.argv[7])
        combined=union(load_bands('finite_bridge_union.csv'),bands)
        write_rows(sys.argv[8],('d','lo','hi_empty_means_infinity'),combined)
    elif sys.argv[1]=='check':
        cores=read_cores(sys.argv[2],True)
        bands=report(verify(sys.argv[3],cores))
        assert bands==load_bands(sys.argv[4])
        combined=union(load_bands('finite_bridge_union.csv'),bands)
        assert combined==load_bands(sys.argv[5])
        print('PASS extension and disjointness from first two methods')
    else:raise ValueError('core, search-cores, search or check')
