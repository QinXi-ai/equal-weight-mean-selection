"""Numerical diagnostics of the two single-type limits."""
import sys
import numpy as np
from fractions import Fraction as F
from finite_bridge_pair_scan import (variant,source,hints,pieces,solve_rec,solve_layer)
from finite_bridge_joint_hints import read_hint


def setup(d,n):
    rec=source(d,n)
    name='finite_bridge_joint_hints_'+('1' if d>=75 else '2')+'.log'
    z=read_hint(name)[d,n]
    step=int(10000*(hints()[d,n]-z))
    return rec,float(hints()[d,n]-F(step,10000)),step


def capacity(rec,add,t,v,scale,top=14,low=0):
    data=variant(rec,v,t,add,scale)
    if not data:return 0
    m,n,t,S,f,p,c,D=data
    V=f(np.linspace(1.e-7,t,69))
    B=S@S
    h=np.array([1.,0.])
    X=f(v)*scale
    for k in range(1,top+1):
        if not solve_layer(h,B,X,k):
            if k<=low:return k-1
            top=k-1
            break
    for k in sorted(range(1,top+1),key=lambda r:(r!=1,r!=low,r)):
        seq=[(X,k)]
        if not solve_rec(seq,h,B,V,m-k,n,True):return k-1
    return top


def run(d,n):
    rec,z,step=setup(d,n)
    t0=float(rec[5])
    print('case',d,n,step,t0,z,flush=True)
    for dt in (8,4,12,0,-5,-10,-15):
        t=t0+dt/1000
        hits=[]
        for add in range(round(.3*n),round(1.01*n)+1):
            bcap=capacity(rec,add,t,z,1.)
            if bcap>=3:hits.append((add,bcap))
        print(d,n,'B',dt,hits,flush=True)
        if not hits:continue
        best=[]
        for add,bcap in sorted(hits,key=lambda v:-v[1]/(v[0]+n))[:5]:
            results=[]
            for du in (37,34,40,43,46,31,28,25,49):
                u=t+du/1000
                scales=pieces(t,u,z)
                if not scales:continue
                a,b=scales
                k=capacity(rec,add,t,u,a,13)
                if k<5:continue
                r=bcap if b==1 else capacity(rec,add,t,z,b)
                results.append((min(k,r),k,r,du))
                if k>=12 and r>=10:break
            if results:best.append((add,max(results)))
        print(d,n,'both',dt,best,flush=True)


if __name__=='__main__':
    for arg in sys.argv[1:]:run(*map(int,arg.split(',')))
