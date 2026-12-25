"""Floating certificates proposed by a single tangent at the current inner cutoff."""
from itertools import combinations
import sys
import numpy as np
from finite_bridge_single_probe import source,params,one,decompose,rotate,quality


def direct(info,k,j,grid=103):
    m,n,t,S,F,p,c,D=info
    mean,var,cond=one(info,k)
    M=m-k
    N=min(n-j,M-1)
    if N<2:return
    V=F(np.linspace(1.e-7,t,grid))
    h,B=cond(j)
    for num in range(N,max(1,N-3),-1):
        data=decompose(V,h,B,M,num)
        if data is None:continue
        center=.2
        stretch=.72
        for it in range(3):
            ts=np.linspace(max(-.93,center-stretch),min(.94,center+stretch),33)[:,None]
            vals=np.maximum(*[quality(a,b,num) for a,b in rotate(*data,ts)])
            idx=np.argmin(vals)
            center=float(ts[idx,0])
            v=float(vals[idx])
            if v>max(.025,stretch):break
            if v< -5.e-4 or it==2:
                if v< -3.e-5:return num,center,v
                break
            stretch/=12


def support(info,k,maybe=4):
    entry=one(info,k)
    if not entry:return
    mean,var,cond=entry
    count=list(range(max(0,int(mean)-maybe),min(k,int(mean)+maybe)+1))
    opts=[]
    if k==1:
        opts=[(0,1)]
    else:
        for ii in combinations(count,3):
            a,b,c=ii
            if not (a<mean<c):continue
            if (mean-a)*(c-mean)<=var+1e-9:continue
            if (mean-b)*(mean-c)+var<=1e-9:continue
            if (mean-a)*(mean-b)+var<=1e-9:continue
            opts.append(ii)
    cache={}
    def get(j):
        if j not in cache:cache[j]=direct(info,k,j)
        return cache[j]
    opts.sort(key=lambda ii:(max(abs(v-mean) for v in ii),ii[-1]-ii[0]))
    for supp in opts:
        if all(get(j) for j in supp):
            return [(j,*get(j)) for j in supp]


def run(d,n,z,add,limit=48,cut=None):
    rec=source(d,n)
    info=params(rec,z,add,cut)
    if not info:return 0
    m,n,t,S,F,p,c,D=info
    if not 0<p<1:return 0
    hi=min(n-1,m-2,limit)
    for k in range(1,hi+1):
        if not support(info,k):return k-1
    return hi


if __name__=='__main__':
    for case in sys.argv[1:]:
        d,n,z=case.split(',')
        d,n,z=int(d),int(n),float(z)
        print(d,n,z,'start',flush=True)
        for add in [7,9,11,13,15,18,21,25,30,36]:
            r=run(d,n,z,add)
            print(d,n,z,add,r,round(r/(n+add),3),flush=True)
