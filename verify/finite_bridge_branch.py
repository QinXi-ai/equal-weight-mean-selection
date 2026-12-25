"""Two balanced affine Bernoulli curves for b=(d+1-n)/d."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import csv
import sys
from finite_bridge_condition import I,gram,low,high,plus,mul,times,proves,sharp,Minimum,Joint
from finite_bridge_regression import rankcap
from finite_bridge_twin import baseline,load_bands,aggregate,write_rows,choose
from finite_bridge_atomic_rows import record,restore


HEAD=('d','n','cut','rotation','tilt','ratio','first_R','second_R')


def profiles(d,n,t,rho,f,w=F(0)):
    b=F(d+1-n,d)
    alpha=1+b/n
    lam=F(d*(n-1),n*(d-1))*alpha
    assert 2<=n<d and 0<lam<1 and 2*b>alpha
    assert abs(t)<1 and abs(rho)<1 and f>0
    c=I(1-lam).sqrt()
    scale=1/I(lam*(1-t*t)).sqrt()
    st=1/I(1-rho*rho).sqrt()
    U=[I(F(d,n)*b),I(-F(d,n)*alpha)]
    V=[I(F(d,n)*(alpha-b)),U[1]]
    W=[scale*(v-t*c*u) for u,v in zip(U,V)]
    Z=[scale*st*(c*u-t*v) for u,v in zip(U,V)]
    co,si=(1-w*w)/(1+w*w),2*w/(1+w*w)
    assert co*co+si*si==1
    def convert(row):
        # x(A+Bx)/(1-2x), expressed at the fixed reference x=1/4.
        a,b=row
        y=a/2+b/8
        dy=2*y+b/8
        return y,dy
    ans=[]
    for xi in (f,-1/f):
        p=convert([u+xi*z for u,z in zip(U,Z)])
        q=convert([(co+xi*si)*u+rho*(xi*co-si)*z for u,z in zip(W,Z)])
        ans.append((I(d+1-n),I(F(1,2)),None,*p,*q))
    return ans


def shape(obj,n,z,R):
    _,g,_,y,dy,w,dw=obj
    G,U,P,C,N,H=gram(g,y,dy,w,dw)
    l=I(-1)
    r=high(4*z-1)
    if not (0<z<F(1,2) and 0<R<F(1,n)):return False
    for sign in (-1,1):
        A=plus(P,times(sign,C))
        if not (proves(A,l,r) and proves(plus(G,times(-1,mul(U,A))),l,r)):return False
    return (proves(plus(H,[I(-F(1,1<<45))]),l,r) and
            proves(plus(times(R,H),times(-1,N)),l,r,24) and
            sharp(H,N,mul(C,C,G,G),max(F(1,2),(n-1)*R),l,r))


@lru_cache(maxsize=512)
def verify(rec):
    d,n,z,t,rho,f,R,S,*turn=rec
    assert 2<=n<d and F(d+1-n,d)>F(n,2*n-1)
    lev=profiles(d,n,t,rho,f,*turn)
    assert shape(lev[0],n,z,R)
    assert shape(lev[1],n,z,S)
    return I(d+1-n)


def propose(d,n):
    import numpy as np
    from finite_bridge_branch_scan import caps,curve
    fun=curve(d,n,n)
    for it,(z0,t0,r0,_,_) in enumerate(caps(d,n,530)):
        if it>5:break
        t,rho=(F(round(v*10**8),10**8) for v in (t0,r0))
        f=F(1)
        def fit(z):
            grid=np.linspace(1e-9,float(z),2501)
            lev=fun(grid,float(t),float(rho))
            upper=[]
            for p,c in lev:
                if min(np.min(p-np.abs(c)),np.min(1-p-np.abs(c)))<=0:return None
                R=rankcap(p,c,0,1)
                D=p*(1-p)+c*c
                margin=(1+np.sqrt(np.maximum(0,1-(c/D)**2)))/2-c*c/D
                if margin.min()<(n-1)*float(R)+2e-7:return None
                upper.append(R)
            return (d,n,z,t,rho,f,*upper)
        z=F(int(z0*10**9),10**9)
        obj=fit(z)
        if not obj:continue
        lo=z
        hi=min(F(49,100),lo+F(1,700))
        for _ in range(8):
            mid=(lo+hi)/2
            probe=fit(mid)
            if probe:
                lo=mid
                obj=probe
            else:hi=mid
        try:
            verify(obj)
        except AssertionError:
            continue
        return obj
    return None


def test(rec,joint=False,replay=None):
    d,n,z=rec[:3]
    X=verify(rec)
    g=Joint(d,n,X,replay=replay) if joint else Minimum(d,n,X)
    trace=[]
    mode=g.certify(z,depth=14,trace=trace)
    return mode,getattr(g,'atoms',[]),[(float(a),float(c)) for tag,a,c in trace if tag=='fail']


def paths(idx):
    return tuple(Path(f'finite_bridge_branch_{part}_{idx}.csv') for part in ('rows','duals','bands'))


def read(idx):
    rows,duals,_=paths(idx)
    data=restore(duals)
    prev=(0,0)
    with rows.open(encoding='ascii') as f:
        rr=csv.reader(f)
        fields0=tuple(next(rr))
        assert fields0 in (HEAD,HEAD+('turn',))
        for d,n,*fields in rr:
            d,n=int(d),int(n)
            assert (d,n)>prev and len(fields)==len(fields0)-2
            prev=(d,n)
            kind,atoms=data.pop((d,n))
            assert kind in ('joint','minimum') and (kind=='joint' or not atoms)
            yield (d,n,*map(F,fields)),kind=='joint',atoms
    assert not data


def check(base,idx):
    rows=[]
    total=0
    for rec,joint,boxes in read(idx):
        d,n=rec[:2]
        assert not any(a<=n and (b is None or n<=b) for a,b in base.get(d,()))
        mode,atoms,fail=test(rec,joint,boxes)
        assert mode=='exchange' and not fail,(d,n)
        assert {tuple(x[:4]):tuple(x[4]) for x in atoms}==boxes
        rows.append((d,n,n))
        total+=len(atoms)
    assert aggregate(rows,base)==load_bands(paths(idx)[-1])
    print('PASS affine branch cells',len(rows),'curves',2*len(rows),'rectangles',total,flush=True)


def search(base,idx,prior,lo,hi,*args):
    from finite_bridge_branch_scan import targets
    rows,duals,bands=paths(idx)
    assert not any(p.exists() for p in (rows,duals,bands))
    lst=list(targets(int(lo),int(hi),prior))
    goals={tuple(map(int,x.split(','))) for x in args if not x.startswith('--')}
    if goals:lst=[p for p in lst if p in goals]
    joint='--joint' in args
    turn='--turn' in args
    if turn:
        from finite_bridge_turn_scan import proposal
    seen=[]
    path=Path(f'finite_bridge_branch_progress_{idx}.log')
    print('proposals',len(lst),flush=True)
    for d,n in lst:
        rec=proposal(d,n) if turn else propose(d,n)
        info=None
        if rec:
            mode,atoms,fail=test(rec,joint)
            info=(float(rec[2]),mode,len(atoms),fail)
            if mode=='exchange':
                seen.append((rec,'joint' if joint else 'minimum',atoms))
        with path.open('a',encoding='ascii') as f:
            print(d,n,info,len(seen),file=f)
    record(duals,seen)
    write_rows(rows,HEAD+(('turn',) if turn else ()),[r for r,k,a in seen])
    data=aggregate([(r[0],r[1],r[1]) for r,k,a in seen],base)
    write_rows(bands,('d','lo','hi_empty_means_infinity'),data)
    print('accepted',len(seen),'bands',len(data),flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    _,mode,prior,idx,*rest=sys.argv
    if mode=='search':search(baseline(prior),idx,prior,*rest)
    elif mode=='check':check(baseline(prior),idx)
    else:raise ValueError(mode)
