"""Optional fast basis selection for projected binary labels.

A numerical basis can only propose a subset of integer atoms. The FLINT
linear solve and the integer matrix product are exact. Replay remains in
projected_laws and is independent of both numerical programs and FLINT.
"""
from collections import Counter
from functools import lru_cache
import ctypes as ct
import json
import os
from pathlib import Path
import sys
from time import process_time,perf_counter
import numpy as np
from flint import fmpz_mat
import rows
import fast_low


CALC=Counter()
P=ct.c_void_p
I=ct.c_int
BUF=ct.POINTER(ct.c_double)
IDS=ct.POINTER(I)


@lru_cache(None)
def load():
    f=Path(os.environ['PROJECTED_BASIS'])
    assert f.is_absolute() and f.exists()
    lib=ct.CDLL(str(f))
    lib.new_candidate_model.argtypes=[I,I,BUF,IDS]
    lib.new_candidate_model.restype=P
    lib.free_candidate_model.argtypes=[P]
    lib.free_candidate_model.restype=None
    lib.find_candidate_basis.argtypes=[P,BUF,IDS,I,I]
    lib.find_candidate_basis.restype=I
    return lib


class Helper:
    ptr=None
    def __init__(self,n,cap):
        A=np.array(rows.matrix(cap,n),dtype='float64',order='C')
        self.m,self.N=A.shape
        self.cols=A.T.astype('int64').tolist()
        b=np.flatnonzero(A[1:len(cap)+1].sum(axis=0)<=2).astype(np.int32)
        assert b.size==self.m
        self.lib=load()
        self.ptr=self.lib.new_candidate_model(self.m,self.N,A.ctypes.data_as(BUF),b.ctypes.data_as(IDS))
        if not self.ptr:raise RuntimeError(('native model rejected',cap,A.shape))
        self.ids=(I*self.m)()
        self.floats=(ct.c_double*self.m)()
        CALC['models']+=1

    def __del__(self):
        if self.ptr:self.lib.free_candidate_model(self.ptr)

    def recover(self,y,idx):
        A=fmpz_mat([self.cols[j] for j in idx]).transpose()
        b=fmpz_mat(self.m,1,y)
        try:
            w,q=A.solve(b).numer_denom()
        except (ValueError,ZeroDivisionError):
            CALC['singular']+=1
            return
        z=list(map(int,w.entries()))
        if min(z)<0:
            CALC['negative']+=1
            return
        assert q>0 and A*w==q*b
        den=int(q)*y[0]
        ans=[(j,k) for j,k in zip(idx,z) if k]
        assert sum(v for _,v in ans)==den
        return json.dumps((den,ans),separators=(',',':'))+'\n'

    def solve(self,y,block=178,iters=480):
        assert len(y)==self.m and y[0]>0
        q=y[0]
        for i,v in enumerate(y):self.floats[i]=v/q
        t=self.lib.find_candidate_basis(self.ptr,self.floats,self.ids,iters,block)
        if t<0:
            CALC[t]+=1
            return
        CALC['steps']+=t
        idx=list(self.ids)
        assert len(set(idx))==len(idx) and all(0<=k<self.N for k in idx)
        return self.recover(y,idx)


@lru_cache(150)
def model(n,cap):
    return Helper(n,cap)


def solve(n,cap,y):
    answer=model(n,cap).solve(y)
    if not answer:
        CALC['fallback']+=1
        answer=fast_low.model(n,cap).solve(y)
    CALC['total']+=1
    return answer


def test(d,n,offset,size,block=128,limit=125):
    import projected_laws as pl
    from projected_binary import Prepared
    from projected_plan import TABLE
    from itertools import islice
    b,rows0=pl.plan(d,n,TABLE[d,n])
    row=max((t for t in rows0 if t[1]==1),key=lambda t:(len(t[3]),t[2]))
    prep=Prepared(d,n,b,row)
    pts=list(islice(prep.records(),offset,offset+size))
    assert pts
    CALC.clear()
    failed=[]
    lines=[]
    cpu=process_time()
    start=perf_counter()
    for i,(k,y) in enumerate(pts):
        out=model(n,k).solve(y,block,limit)
        if not out:failed.append(i)
        lines.append(out)
    print('attempt',d,n,row[0],len(lines),'fail',len(failed),'time',
          round(perf_counter()-start,3),'cpu',round(process_time()-cpu,3),dict(CALC),flush=True)
    for i,((k,y),line) in enumerate(zip(pts,lines,strict=True)):
        if not line:line=fast_low.model(n,k).solve(y)
        assert line and fast_low.check(k,n,y,line)
    print('PASS full integer replay',d,n,len(pts),flush=True)


if __name__=='__main__':
    assert __debug__
    for d,n,offset in [(48,15,5400),(45,14,27200),(49,16,8000)]:
        test(d,n,offset,*map(int,sys.argv[1:]))
