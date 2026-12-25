"""Shift the tangent contact inside a certified regression interval."""
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
from functools import lru_cache
import sys

from finite_bridge_single import (conditioned,produce,integer,parameters,geometry,
    baseline,aggregate,paths,write,read,load_bands,save,check_boxes)
from finite_bridge_single_rows import cells,target
from finite_bridge_strata import inner
from finite_bridge_regression import candidates,materialize,verify
from finite_bridge_regression_audit import polynomial


def contact(rec,t):
    return (*rec[:5],t,rec[-1])


def check(rec,proof,stats=None):
    t,extension,cert=proof
    d,n,h,H,m,t0,tool=rec
    assert 0<t<cert[0] and 3<=H and H in (h,h-1) and h<m<=n<d
    if len(extension)==3:
        from finite_bridge_nested import verify as nested
        X=nested(rec,integer(cert[1]),t,extension,stats)
    elif extension:
        assert t0<t<=extension[0]
        X=verify(rec,extension)
        if stats is not None:
            polynomial(parameters(*rec[:5]),rec,extension,stats)
    else:
        assert t<=t0 and inner(*rec)
        X=parameters(*rec[:5])[0]
    conditioned(contact(rec,t),cert,stats)
    return X


@lru_cache(maxsize=1)
def hints():
    # These are only suggestions. Replay reconstructs every bound.
    rows={}
    for i in (1,2,3,4,5,6,7):
        log=Path(f'finite_bridge_regression_progress_single{i}.log')
        if not log.is_file():continue
        for line in log.read_text(encoding='ascii').splitlines():
            d,n,z,*_=line.split()
            if z!='None':rows[int(d),int(n)]=F(z)
    return rows


def search_choices(rec,z,steps,limit=14):
    from finite_bridge_single_scan import run
    d,n,h,H,m,t0,tool=rec
    candidates=[]
    for step in steps:
        t=t0+F(step,1000)
        if not 0<t<z or (z-t)**2>=t*t*(1-2*z):continue
        vals=set()
        for ratio in (.52,.45,.58,.40,.65,.36):
            add=round(n*ratio)
            if add in vals or n+add>=d:continue
            vals.add(add)
            K=run(d,n,float(z),add,min(limit,n-1),float(t))
            if K:candidates.append((K/(n+add),K,t,n+add))
            if K>=.27*(n+add):break
        if candidates and max(candidates)[0]>=.28:break
    return sorted(candidates,reverse=True)


def try_slide(rec,z,joint,steps,top=3,detail=False,nested=False,options=None,water=False):
    d,n,h,H,m,t0,tool=rec
    opts=search_choices(rec,z,steps) if options is None else options
    if not opts:return None,'no-levels'
    rows=None
    prior={}
    report=[]
    for ratio,K,t,M in opts[:top]:
        work=contact(rec,t)
        tag=(int((t-t0)*1000),M,K)
        if detail:print('try',d,n,tag,flush=True)
        if K<2:report.append((*tag,'skip'));continue
        mode,atoms,fail,used,why=geometry(work,M,z,K,joint,{} if water else None,refined=True)
        if mode!='exchange':
            report.append((*tag,mode,why))
            continue
        ext=()
        if t>t0 and nested:
            from finite_bridge_nested import search as seek
            ext=seek(rec,M,t)
        if t>t0 and not ext and (not nested or nested=='fallback'):
            if rows is None:rows=list(candidates(rec,20))
            for row in rows:
                if row[0]<t:continue
                if row not in prior:prior[row]=materialize(rec,row)
                ext=prior[row]
                if ext:break
        if t>t0 and not ext:
            report.append((*tag,'extension'))
            continue
        data=tuple(produce(work,M,z,K))
        if not data:
            report.append((*tag,'no-exact'))
            continue
        if len(data)!=K:
            mode,atoms,fail,used,why=geometry(work,M,z,len(data),joint,{} if water else None,refined=True)
            if mode!='exchange':
                report.append((*tag,'truncated',len(data)))
                continue
        proof=t,ext,(z,F(M),data)
        check(rec,proof)
        check(rec,proof,Counter())
        return (proof,atoms),('PASS',*tag,len(data),len(ext[-1]) if ext else 0,len(atoms))
    return None,report


def search(prior,idx,lo,hi,source,*args):
    rows,jpath,dpath,summary=paths(idx)
    assert not any(p.exists() for p in (rows,jpath,dpath,summary))
    goals={tuple(map(int,p.split(','))) for p in args if not p.startswith('--')}
    water='--water' in args
    joint=water or '--joint' in args
    flags=dict(s[2:].split('=',1) for s in args if s.startswith('--') and '=' in s)
    shift=F(flags.get('shift','0'))
    steps=list(map(int,flags.get('steps','10,14,7,17,4,20').split(',')))
    top=int(flags.get('top','3'))
    cases=cells(prior,source,lo,hi,goals)
    suggestions=hints()
    if 'hints' in flags:
        from finite_bridge_joint_hints import read_hint
        suggestions=read_hint(flags['hints'])
        cases=[rec for rec in cases if rec[:2] in suggestions]
    print('proposals',len(cases),flush=True)
    found=[]
    progress=Path(f'finite_bridge_regression_progress_{idx}.log')
    if 'fine' in flags:
        import json
        hints2=json.loads(Path(flags['fine']).read_text(encoding='ascii'))
    for rec in cases:
        d,n,h,H,m,t,tool=rec
        cut=suggestions.get((d,n)) or target(rec)
        if not cut:continue
        cut-=shift
        options=None
        if 'fine' in flags:
            entries=next((v for a,b,s,v in hints2 if (a,b)==(d,n) and F(str(s))==shift),[])
            options=[(r,k,t+F(step,1000),M) for r,k,step,M in entries]
        nested='fallback' if '--fallback' in args else '--nested' in args
        result,info=try_slide(rec,cut,joint,steps,top,'--detail' in args,nested,options,water)
        if result:
            proof,atoms=result
            name=('joint' if joint else 'minimum')+'/'+tool
            found.append(((d,n,n,h,H,m,t),name,proof,atoms))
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
    for rec,joint,proof,boxes in read(idx):
        d,n,h,H,m,t0,tool=rec
        assert not any(l<=n and (r is None or n<=r) for l,r in base.get(d,()))
        X=check(rec,proof,stats if independent else None)
        t,extension,(z,M,blocks)=proof
        if independent:check_boxes(d,n,X,boxes,stats)
        else:
            result=geometry(contact(rec,t),integer(M),z,len(blocks),joint,boxes,refined=True)
            mode,atoms,fail,_,_=result
            assert mode=='exchange' and not fail
            assert {tuple(x[:4]):tuple(x[4]) for x in atoms}==boxes
            stats['rectangles']+=len(atoms)
        data.append((d,n,n,h,H,m,t0))
    assert aggregate(data,base)==load_bands(paths(idx)[-1])
    print('PASS','independent' if independent else 'replay','shifted contact cells',len(data),
          dict(stats),flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    _,mode,prior,idx,*args=sys.argv
    assert idx.startswith('slide')
    if mode=='search':search(prior,idx,*args)
    elif mode in ('check','audit'):replay(prior,idx,mode=='audit')
    else:raise ValueError(mode)
