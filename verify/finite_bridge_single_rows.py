"""Search and replay finite high-prototype certificates."""
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
from math import ceil
from functools import lru_cache
import sys

from finite_bridge_single import (parameters,integer,geometry,check,check_boxes,produce,
    baseline,load_bands,paths,read,shapes,write,save,aggregate)
from finite_bridge_regression import Minimum


def cells(prior,source,lo,hi,goals=()):
    base=baseline(prior)
    want={(d,n) for d,l,r in load_bands(source) for n in range(l,r+1)}
    files=[f'finite_bridge_{kind}_shapes_{i}.csv' for kind in ('closed','atomic') for i in (1,2)]
    cases=sorted(rec for file in files for rec in shapes(file)
                 if int(lo)<=rec[0]<=int(hi) and rec[:2] in want
                 and (not goals or rec[:2] in goals)
                 and not any(l<=rec[1] and (r is None or rec[1]<=r) for l,r in base.get(rec[0],())))
    assert len({r[:2] for r in cases})==len(cases)
    return cases


def target(rec):
    d,n,h,H,m,t,tool=rec
    X=parameters(d,n,h,H,m)[0]
    g=Minimum(d,n,X)
    unit=4000
    left=int(t*unit)
    right=ceil((1.22+.00017*d)*unit/d**(1/3))
    right=max(right,left+1)
    def good(top):
        return g.certify(F(top,unit),depth=13)=='exchange'
    step=16
    if not good(right):
        while right<unit*.48:
            left=right
            right+=step
            if good(right):break
            step*=2
        else:return None
    else:
        while right-step>left:
            if not good(right-step):
                left=right-step
                break
            right-=step
            step*=2
    while right>left+1:
        mid=(right+left)//2
        if good(mid):right=mid
        else:left=mid
    return F(right,unit)


def trial(rec,z,joint=False,detail=False):
    from finite_bridge_single_scan import run
    d,n,h,H,m,t,tool=rec
    if not z or not t<z<F(1,2) or (z-t)**2>=t*t*(1-2*z):return None,'cut'
    opts=[]
    used=set()
    for frac in (.55,.62,.48,.42,.69,.36,.76,.28):
        add=round(n*frac)
        if add in used or n+add>=d:continue
        used.add(add)
        count=run(d,n,float(z),add,limit=n-1)
        if count>0:opts.append((count/(n+add),count,n+add))
        if detail:print('option',d,n,round(float(z),6),add,count,flush=True)
        if count>=.31*(n+add):break
    if not opts:return None,'no-levels'
    best=None
    for ratio,K,M in sorted(opts,reverse=True)[:2]:
        mode,atoms,fail,used,why=geometry(rec,M,z,K,joint)
        best=(M,K,mode,fail,why)
        if mode!='exchange':continue
        if K>=10 and not joint:
            for cap in (max(3,K//2),max(4,3*K//4)):
                mode1,atoms1,*rest=geometry(rec,M,z,cap,joint)
                if mode1=='exchange':
                    K=cap
                    atoms=atoms1
                    break
        data=tuple(produce(rec,M,z,K))
        if not data:continue
        if len(data)!=K:
            mode,atoms,fail,used,why=geometry(rec,M,z,len(data),joint)
            best=(M,len(data),mode,fail,why)
            if mode!='exchange':continue
        cert=(z,F(M),data)
        check(rec,cert)
        check(rec,cert,Counter())
        return (cert,atoms),('PASS',M,len(data),len(atoms))
    return None,best


def search(prior,idx,lo,hi,source,*args):
    rows,jpath,dpath,summary=paths(idx)
    assert not any(p.exists() for p in (rows,jpath,dpath,summary))
    goals={tuple(map(int,p.split(','))) for p in args if not p.startswith('--')}
    joint='--joint' in args
    shift=next((F(s.split('=')[1]) for s in args if s.startswith('--shift=')),F(0))
    cases=cells(prior,source,lo,hi,goals)
    print('proposals',len(cases),flush=True)
    found=[]
    progress=Path(f'finite_bridge_regression_progress_{idx}.log')
    for rec in cases:
        d,n,h,H,m,t,tool=rec
        cut=target(rec)
        cut=cut-shift if cut else cut
        print('try',d,n,float(cut) if cut else '-',flush=True)
        result,info=trial(rec,cut,joint,'--detail' in args)
        if result:
            cert,atoms=result
            name=('joint' if joint else 'minimum')+'/'+tool
            found.append(((d,n,n,h,H,m,t),name,cert,atoms))
            write(jpath,dpath,found)
        with progress.open('a',encoding='ascii') as f:
            print(d,n,str(cut),info,len(found),file=f)
    write(jpath,dpath,found)
    save(rows,summary,[entry[0] for entry in found],baseline(prior))
    print('accepted',len(found),flush=True)


def replay(prior,idx,independent=False):
    base=baseline(prior)
    data=[]
    stats=Counter()
    for rec,joint,cert,boxes in read(idx):
        d,n,h,H,m,t,tool=rec
        assert not any(l<=n and (r is None or n<=r) for l,r in base.get(d,()))
        check(rec,cert,stats if independent else None)
        z,M,blocks=cert
        if independent:
            check_boxes(d,n,parameters(*rec[:5])[0],boxes,stats)
        else:
            mode,atoms,fail,_,_=geometry(rec,integer(M),z,len(blocks),joint,boxes)
            assert mode=='exchange' and not fail
            assert {tuple(x[:4]):tuple(x[4]) for x in atoms}==boxes
            stats['rectangles']+=len(atoms)
        data.append((d,n,n,h,H,m,t))
    assert aggregate(data,base)==load_bands(paths(idx)[-1])
    print('PASS','independent' if independent else 'replay','single prototype cells',len(data),
          dict(stats),flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    _,mode,prior,idx,*args=sys.argv
    assert idx.startswith('single')
    if mode=='search':search(prior,idx,*args)
    elif mode in ('check','audit'):replay(prior,idx,mode=='audit')
    else:raise ValueError(mode)
