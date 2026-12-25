"""Generate and independently replay two-prototype proofs."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import sys
from finite_bridge_pair import (check,attempt,integer,contact,geometry,check_boxes,parameters,second_cap)
from finite_bridge_single import paths,read,write,save,aggregate,baseline,load_bands
from finite_bridge_slide import hints


def method(idx):
    if idx.startswith(('pairv','pairb')):return 'waterpacked'
    if idx.startswith('pairw'):return 'water'
    if idx.startswith('pairc'):return 'clipped'
    if idx.startswith('pairk'):return 'packed'
    if idx.startswith('pairx'):return 'outlier'
    return True


def search(prior,idx,*args):
    from finite_bridge_single_scan import source
    rows,jpath,dpath,summary=paths(idx)
    assert not any(p.exists() for p in (rows,jpath,dpath,summary))
    base=baseline(prior)
    joint='--minimum' not in args
    cutpoints={}
    for flag in args:
        if not flag.startswith('--newcut='):continue
        lines=Path(flag.split('=',1)[1]).read_text(encoding='ascii').splitlines()
        for line in lines:
            a,b,initial,step,*detail=line.split()
            if step=='-':continue
            hh,name=detail
            cutpoints[int(a),int(b)]=F(initial)+F(int(step),1000),int(hh),name
    found=[]
    done=set()
    for x in args:
        if x.startswith('--'):continue
        d,n,add,delta,gap,K,*rest=map(int,x.split(','))
        if (d,n) in done:continue
        if any(a<=n and (b is None or n<=b) for a,b in base.get(d,())):continue
        rec=source(d,n)
        d,n,h,H,m,t0,tool=rec
        z=hints()[d,n]-(F(rest[0],10000) if rest else 0)
        t=t0+F(delta,1000)
        u=t+F(gap,1000)
        if (d,n) in cutpoints:
            t0,H,tool=cutpoints[d,n]
            rec=d,n,h,H,m,t0,tool
        mode=method(idx)
        subcap=rest[1] if idx.startswith('pairb') else None
        if subcap is not None:assert 1<=subcap<=K
        res,info=attempt(rec,n+add,t,u,z,K,joint,'--lp' in args,'--detail' in args,mode,subcap)
        if res:
            proof,atoms=res
            name=('joint' if joint else 'minimum')+'/'+tool
            found.append(((d,n,n,h,H,m,t0),name,proof,atoms))
            write(jpath,dpath,found)
            done.add((d,n))
        with Path(f'finite_bridge_regression_progress_{idx}.log').open('a',encoding='ascii') as f:
            print(x,info,len(found),file=f)
        print(x,info,len(found),flush=True)
    write(jpath,dpath,found)
    save(rows,summary,[v[0] for v in found],base)


def replay(prior,idx,independent=False):
    base=baseline(prior)
    data=[]
    stats=Counter()
    for rec,joint,proof,boxes in read(idx):
        d,n,h,H,m,t0,tool=rec
        assert not any(l<=n and (r is None or n<=r) for l,r in base.get(d,()))
        t,u,z,M,ext,blocks=proof
        subcap=second_cap(blocks) if idx.startswith('pairb') else None
        check(rec,proof,stats if independent else None,subcap)
        if independent:
            if method(idx) in ('water','waterpacked'):
                from finite_bridge_water_clipped import Guard
                check_boxes(d,n,parameters(*rec[:5])[0],boxes,stats,Guard)
            else:check_boxes(d,n,parameters(*rec[:5])[0],boxes,stats)
        else:
            sharpen=method(idx)
            result=geometry(contact(rec,t),integer(M),z,len(blocks),joint,boxes,
                            refined=sharpen,second=u,subcap=subcap)
            mode,atoms,fail,_,_=result
            assert mode=='exchange' and not fail
            assert {tuple(x[:4]):tuple(x[4]) for x in atoms}==boxes
            stats['rectangles']+=len(atoms)
        data.append((d,n,n,h,H,m,t0))
    assert aggregate(data,base)==load_bands(paths(idx)[-1])
    print('PASS','independent' if independent else 'replay','two-prototype cells',
          len(data),dict(stats),flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    _,mode,prior,idx,*args=sys.argv
    assert idx.startswith('pair')
    if mode=='search':search(prior,idx,*args)
    elif mode in ('check','audit'):replay(prior,idx,mode=='audit')
    else:raise ValueError(mode)
