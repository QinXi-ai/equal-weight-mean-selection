"""Keep a zero maximum in the selected rational type when every act bound is zero."""
import os
from sys import argv
from pathlib import Path
from fractions import Fraction
from json import dump
from inspect import getsource
from types import FunctionType
from review_r8_slope import REPAIRS,imports


def verify(maxdepth=54,limit=250000,quiet=False):
    assert __debug__
    Bmax=Vmax-quarter+defect
    todo=[((F(0),Bmax,F(0),e,F(0),F(1)),0)]
    vol=count=skips=depth=0
    maxima={}
    issues=Counter()
    while todo:
        b,n=todo.pop()
        l,h,a,c,x,y=b
        v=box(*b)
        if isinstance(v,dict):
            vol+=(h-l)*(c-a)*(y-x)
            count+=1
            depth=max(depth,n)
            if not v:skips+=1
            for k,val in v.items():
                maxima[k]=max(maxima.get(k,F(0)),up(val))
            if not quiet and count%10000==0:
                print('progress',count,skips,depth,issues,flush=True)
            continue
        issues[v]+=1
        if n>=maxdepth or count>limit:
            z=box(*b,debug=True)
            if isinstance(z,dict):z={k:round(float(v),5)for k,v in z.items()}
            print('FAIL',case,cut,fall,v,tuple(round(float(i),6) for i in b),
                  n,count,issues,z,flush=True)
            return False
        scores=((h-l)/(h+F('.1')),3*(c-a),y-x)
        idx=2*max(range(3),key=scores.__getitem__)
        t=(b[idx]+b[idx+1])/2
        for fresh in ((b[idx],t),(t,b[idx+1])):
            todo.append((b[:idx]+fresh+b[idx+2:],n+1))
    assert vol==Bmax*e and type(vol) is F
    assert all(type(v) is F for v in maxima.values())
    print('PASS',case,cut,fall,'boxes',count,'excluded',skips,'depth',depth,'volume',vol,flush=True)
    if not quiet:
        for k,v in maxima.items():print(k,'<=',-((-v*10**6)//1),'/ 1000000')
    return count,skips,maxima



def recipe(path,engine,*keys):
    assert engine in ('default','fraction')
    names=keys or REPAIRS
    assert len(names)==len(set(names)) and all(k in REPAIRS for k in names)
    jobs=[[f'shm_r8_exact_{engine}_{key}.log',['review_r8_exact.py',engine,key]]
          for key in names]
    files=imports(Path(__file__).name)
    with open(path,'x',encoding='utf-8',newline='\n') as dst:
        dump({'files':files,'jobs':jobs,'parallel':len(jobs)},dst,indent=1)
        dst.write('\n')


def run(engine,names):
    assert engine in ('default','fraction')
    if engine=='fraction':os.environ['COLT_FRACTION']='1'
    import review_r8_wide as wide
    import review_r8_signed as signed
    g=wide.g
    if engine=='fraction':assert g.F is Fraction
    old=g.verify,wide.sector
    src=getsource(g.verify)
    assert src.count('maxima.get(k,0)')==1
    assert getsource(verify)==src.replace('maxima.get(k,0)','maxima.get(k,F(0))')
    def sector(*args,**kw):
        assert kw=={'limit':15000}
        return old[1](*args,limit=45000)
    try:
        g.verify=FunctionType(verify.__code__,vars(g),verify.__name__,verify.__defaults__)
        wide.sector=sector
        signed.run(engine,names)
    finally:g.verify,wide.sector=old
    print('PASS R8 exact',names or list(REPAIRS),flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1:2]==['recipe']:recipe(*argv[2:])
    else:run(argv[1],argv[2:])

