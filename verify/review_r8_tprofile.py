"""Optional bisection in the physical profile t=T/N at a failed R8 box."""
from contextlib import contextmanager
from collections import Counter
from json import dump
import os
from pathlib import Path
from sys import argv
from review_r8_focus import HARD
from review_r8_slope import imports


@contextmanager
def restrict(g,l,h):
    old=g.truT,g.capBackup,g.ubT,g.ubC,g.ubH,g.ubG,g.ubChi
    try:
        R,S=g.chiN
        low,Gplus,sig,tup,Tmax,Scap,Gfloor,emin=g.capBackup
        assert 0<g.truT<=l<h<=tup/S**2 and h*g.stz<1
        low=max(low,1-h*g.stz)
        top=min(g.ubChi,1-l*g.stx)
        if low>top:
            yield False
            return
        g.truT=l
        g.ubChi=top
        g.ubT=max(g.ubT,l*R**2)
        c=min(l*(1-l*g.stz),h*(1-h*g.stz))
        g.ubC=max(g.ubC,c*R**2)
        g.ubH=max(g.ubH,g.root(g.ubC*g.ubU))
        g.ubG=max(g.ubG,g.root(g.ubU*low/h)/S)
        Gplus=min(Gplus,g.sqrt(g.down_top*top/l)/R)
        sig=min(sig,g.stz*g.sqrt(g.down_top*h/low)/R)
        emin=max(emin,g.kap*l*g.ubH/(S*g.down_top*(1-2*l/S)))
        g.capBackup=low,Gplus,sig,h*S**2,Tmax,Scap,Gfloor,emin
        yield g.ubG<=Gplus and g.ubT<=h*S**2
    finally:g.truT,g.capBackup,g.ubT,g.ubC,g.ubH,g.ubG,g.ubChi=old


def coupled(g,box,stats):
    def check(B0,B1,y0,y1,x0,x1,debug=False):
        args=B0,B1,y0,y1,x0,x1
        first=box(*args,debug=debug)
        if debug or isinstance(first,dict):return first
        size=max((B1-B0)/(B1+g.F('.1')),3*(y1-y0),x1-x0)
        if size>g.F('.28'):return first
        maxdepth=1+sum(size<=g.F(d) for d in ('.18','.08','.04','.02'))
        a,b=g.truT,g.capBackup[3]/g.chiN[1]**2
        assert 0<a<b
        mid=(a+b)/2
        todo=[(a,mid,1),(mid,b,1)]
        length=g.F(0)
        out={}
        while todo:
            l,h,d=todo.pop()
            with restrict(g,l,h) as ok:
                result=box(*args) if ok else {}
            if isinstance(result,dict):
                stats['leaf']+=1
                length+=h-l
                for name,value in result.items():
                    out[name]=max(out.get(name,g.F(0)),value)
            elif d<maxdepth:
                mid=(l+h)/2
                todo.extend(((l,mid,d+1),(mid,h,d+1)))
            else:
                stats['failed']+=1
                return result
        assert length==b-a
        stats['rescued']+=1
        return out
    check.counters=stats
    return check


def run(engine,names):
    assert engine in ('default','fraction')
    if engine=='fraction':os.environ['COLT_FRACTION']='1'
    import review_r8_focus as focus
    import review_r8_wide as wide
    g=wide.g
    original=wide.sector
    stats=Counter()
    def sector(*args,**kwargs):
        old=g.box
        try:
            g.box=coupled(g,old,stats)
            return original(*args,**kwargs)
        finally:g.box=old
    try:
        wide.sector=sector
        focus.run(engine,names)
    finally:wide.sector=original
    print('PASS R8 t-profile',names or list(HARD),stats['leaf'],stats['rescued'],stats['failed'],flush=True)


def recipe(path,engine,*keys):
    assert engine in ('default','fraction')
    names=keys or HARD
    assert len(names)==len(set(names)) and all(k in HARD for k in names)
    jobs=[[f'shm_r8_tprofile_{engine}_{key}.log',['review_r8_tprofile.py',engine,key]]
          for key in names]
    files=imports(Path(__file__).name)
    with open(path,'x',encoding='utf-8',newline='\n') as dst:
        dump({'files':files,'jobs':jobs,'parallel':len(jobs)},dst,indent=1)
        dst.write('\n')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1:2]==['recipe']:recipe(*argv[2:])
    else:run(argv[1],argv[2:])
