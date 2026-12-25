"""Independent direct or high-group certificates for each orthogonal curve."""
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
import json
import sys

from finite_bridge_branch import profiles,shape,Minimum,Joint,I
from finite_bridge_regression import (outer,high_bounds,support,endpoint,
        argmax_quad,group_parameters,rankcap,up)
from finite_bridge_regression_rows import plain,parse
from finite_bridge_atomic_rows import record,restore
from finite_bridge_twin import baseline,load_bands,aggregate,write_rows
from finite_bridge_branch_audit import moments,check_boxes,geometry,rank
from finite_bridge_regression_audit import polynomial


def check_high(obj,n,z,cert):
    z0,R,Q,M,P,qmax,groups=cert
    K=len(groups)
    assert 1<=K<n and 0<z0<z<F(1,2)
    assert shape(obj,n,z0,R)
    assert outer(obj,n,z0,z,R,Q,K)
    assert high_bounds(obj,z0,z,M,P,qmax)
    for k,(a,b,c,segments) in enumerate(groups,1):
        l,r,Gamma=support(k,Q,M,P,qmax)
        assert a>=1+(1+c)*Gamma and c>=0 and segments
        for hi,beta,Rl,Rh in segments:
            assert l<hi<=r and beta>0
            assert beta>=argmax_quad(a,b,c,l,hi)
            assert endpoint(obj,z0,n-k+1,l,beta,Rl)
            assert endpoint(obj,z0,n-k+1,hi,beta,Rh)
            l=hi
        assert l==r


def check(rec,cert):
    d,n,z,t,rho,f,w=rec
    assert 2<=n<d and F(d+1-n,d)>F(n,2*n-1)
    assert 0<z<F(1,2) and len(cert)==2
    levels=profiles(d,n,t,rho,f,w)
    for obj,part in zip(levels,cert):
        if len(part)==1:assert shape(obj,n,z,part[0])
        else:check_high(obj,n,z,part)


def audit(rec,cert,stats):
    d,n,z,t,rho,f,w=rec
    levels=profiles(d,n,t,rho,f,w)
    moments((d,n,z,t,rho,f,None,None,w),levels)
    for obj,part in zip(levels,cert):
        if len(part)==1:
            rank(geometry(obj,z),part[0],max(F(1,2),(n-1)*part[0]))
            stats['direct']+=1
        else:
            z0,R,Q,M,P,qmax,groups=part
            rank(geometry(obj,z0),R,max(F(1,2),(n-1)*R))
            polynomial(obj,(d,n,None,None,n,z0,None),(z,*part[1:]),stats)
            stats['regression']+=1


def fit(rec,low,idx,maxK=12):
    import numpy as np
    from finite_bridge_turn_scan import family
    d,n,z,t,rho,f,w=rec
    obj=profiles(d,n,t,rho,f,w)[idx]
    def calc(x):
        return family(d,n)(x,float(t),float(rho),float(f),float(w))[idx]
    xs=np.linspace(1.e-10,float(z),4097)
    p,c=calc(xs)
    if np.any(np.abs(c)>=np.minimum(p,1-p)):return
    R=rankcap(p,c,0,1)
    if shape(obj,n,z,R):return (R,)
    D=p*(1-p)+c*c
    top=np.max((n-1)*float(R)+c*c/D-(1+np.sqrt(np.maximum(0,1-(c/D)**2)))/2)
    if top<0:return
    if low>=z:return
    for frac in (1.,.996,.988):
        z0=F(int(float(low)*frac*1e9),10**9)
        if not shape(obj,n,z0,R):continue
        grid=np.linspace(float(z0),float(z),1025)
        H,C=calc(grid)
        if np.min(C)<=0:continue
        A=H*(1-H)+C*C
        Q=rankcap(H,C,0,1)
        if not 0<Q<R:continue
        M=up(np.max(C*(1-H)/A))
        P=up(np.max(C*H/A))
        q=up(np.max(1-H))
        K=max(1,int(np.ceil((top+4e-7)/float(R-Q))))
        if K>maxK or K>=n or K*Q>F(1,2):continue
        if not outer(obj,n,z0,z,R,Q,K):continue
        if not high_bounds(obj,z0,z,M,P,q):continue
        l,r,gm=support(K,Q,M,P,q)
        if H[0]+float(r)*C[0]>=1:continue
        return (z0,R,Q,M,P,q,K)


def trial(rec,joint,replay=None,depth=14):
    d,n,z=rec[:3]
    X=I(d+1-n)
    guard=Joint(d,n,X,replay=replay) if joint else Minimum(d,n,X)
    trace=[]
    mode=guard.certify(z,depth=depth,trace=trace)
    return mode,getattr(guard,'atoms',[]),[(float(a),float(c)) for tag,a,c in trace if tag=='fail']


def materialize(rec,parts):
    import numpy as np
    from finite_bridge_turn_scan import family
    d,n,z,t,rho,f,w=rec
    levels=profiles(d,n,t,rho,f,w)
    out=[]
    for i,part in enumerate(parts):
        if len(part)==1:
            out.append(part)
            continue
        z0,R,Q,M,P,qmax,K=part
        y=np.linspace(1e-9,float(z0),4097)
        Y,W=family(d,n)(y,float(t),float(rho),float(f),float(w))[i]
        groups=[]
        for k in range(1,K+1):
            profile=group_parameters((d,n,None,None,n,z0,None),levels[i],
                                     Y,W,(Q,M,P,qmax),k)
            if profile is None:return
            groups.append(profile)
        out.append((*part[:-1],tuple(groups)))
    result=tuple(out)
    check(rec,result)
    return result


def candidates(d,n,steps=550,limit=12):
    from finite_bridge_turn_grid import options
    for row in options(d,n,limit,steps):
        z,t,rho,f,w,l0,l1=[F(round(v*1e9),10**9) for v in row]
        rec=(d,n,z,t,rho,f,w)
        a=fit(rec,l0,0,limit)
        if not a:continue
        b=fit(rec,l1,1,limit)
        if not b:continue
        yield rec,(a,b)


def details(parts):
    return [0 if len(a)==1 else a[-1] for a in parts]


def solve(d,n,joint):
    checked=0
    first=None
    for rec,parts in candidates(d,n):
        if checked>=4:break
        label=(float(rec[2]),details(parts))
        if first is None:first=label
        mode,atoms,fail=trial(rec,joint)
        if mode!='exchange':return None,(label,mode,len(atoms),fail)
        checked+=1
        cert=materialize(rec,parts)
        if cert:return (rec,cert,atoms),(label,mode,len(atoms),checked)
    return None,(first,'fit',checked)


def paths(idx):
    return [Path(f'finite_bridge_turn_{part}_{idx}.{ext}') for part,ext in
            [('rows','jsonl'),('duals','csv'),('bands','csv')]]


def search(prior,idx,lo,hi,*args):
    from finite_bridge_branch_scan import targets
    base=baseline(prior)
    joint='--joint' in args
    focus={tuple(map(int,a.split(','))) for a in args if not a.startswith('--')}
    cases=[(d,n) for d,n in targets(int(lo),int(hi),prior) if not focus or (d,n) in focus]
    p,duals,bands=paths(idx)
    assert not any(q.exists() for q in (p,duals,bands))
    progress=Path(f'finite_bridge_turn_progress_{idx}.log')
    found=[]
    print('proposals',len(cases),flush=True)
    with p.open('x',encoding='ascii') as output:
        for d,n in cases:
            result,info=solve(d,n,joint)
            if result:
                rec,cert,atoms=result
                found.append((rec,'joint' if joint else 'minimum',atoms))
                print(json.dumps([d,n,plain(rec[2:]),plain(cert)],separators=(',',':')),
                      file=output,flush=True)
            with progress.open('a',encoding='ascii') as f:
                print(d,n,info,len(found),file=f)
    record(duals,found)
    rows=aggregate([(r[0],r[1],r[1]) for r,k,a in found],base)
    write_rows(bands,('d','lo','hi_empty_means_infinity'),rows)
    print('accepted',len(found),flush=True)


def replay(prior,idx,independent=False):
    base=baseline(prior)
    rows,duals,bands=paths(idx)
    data=restore(duals)
    prev=(0,0)
    recovered=[]
    stats=Counter()
    for line in rows.read_text(encoding='ascii').splitlines():
        d,n,values,part=json.loads(line)
        assert type(d) is type(n) is int and (d,n)>prev
        prev=(d,n)
        assert not any(l<=n and (r is None or n<=r) for l,r in base.get(d,()))
        rec=(d,n,*parse(values))
        cert=parse(part)
        kind,boxes=data.pop((d,n))
        assert kind in ('joint','minimum') and (kind=='joint' or not boxes)
        if independent:
            audit(rec,cert,stats)
            check_boxes(d,n,I(d+1-n),boxes,stats)
        else:
            check(rec,cert)
            mode,atoms,fail=trial(rec,kind=='joint',boxes)
            assert mode=='exchange' and not fail
            assert {tuple(x[:4]):tuple(x[4]) for x in atoms}==boxes
            stats['rectangles']+=len(atoms)
        recovered.append((d,n,n))
    assert not data and aggregate(recovered,base)==load_bands(bands)
    print('PASS','independent' if independent else 'replay',
          'orthogonal regressions',len(recovered),dict(stats),flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    _,mode,*args=sys.argv
    if mode=='search':search(*args)
    elif mode in ('check','audit'):replay(*args,independent=mode=='audit')
    elif mode=='screen':
        for arg in args:
            d,n=map(int,arg.split(','))
            result=next(candidates(d,n),None)
            if not result:
                print(d,n,None,flush=True)
                continue
            rec,parts=result
            print(d,n,round(float(rec[2]),6),details(parts),flush=True)
    else:raise ValueError(mode)
