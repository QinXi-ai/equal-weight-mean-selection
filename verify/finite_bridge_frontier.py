"""Propose tail caps at the last feasible single-coordinate spectrum.

The approximate spectral boundary only proposes dyadic caps.  Every row
is certified by the unchanged rational and outward interval tests.
"""
from fractions import Fraction as F
from math import sqrt
import sys
from finite_bridge_twin import (values,choose,sparse_moments,positive_law,
        load_bands,baseline,save,I)
import finite_bridge_tight_rows as rows
import finite_bridge_center
import finite_bridge_gradient
import finite_bridge_offset
from universal_geom_min_guard import Guard as Minimum


def propose(d,n,h,X,g,p,H,m):
    left=sparse_moments(X,H)
    if left is None:return
    gs,u,an,vn,cn=left
    if H==h-1:
        G=gs+(gs-1)*u
        L=1-u*u/G
        dL=-2*u/G+(gs-1)*u*u/G**2
        an,vn=an*L+vn*(1+u-L),(1+u)*(vn+(an-vn)*dL)
        cn=I(0)
    sp=positive_law(d,h,m,p,an,vn,cn,center=True)
    if not sp:return
    _,a,v,_=map(float,sp)
    y,dy=a/m,v/m
    j=h-1
    w=sqrt((y-j/(m-1))**2+j*(m-h)/(m*(m-1)**2))
    dw=(y-j/(m-1))*dy/w
    g=float(g)
    c=((a-j)*(h-a))/(m*(y*(1-y)+w*w))*.996
    G0=(1-c)/m
    def room(z):
        u=2*z/(1-g)-1
        A=g*y+(g*dy-y)*u
        C=g*w+(g*dw-w)*u
        Y=(1+u)*A/(1-2*z)
        W=(1+u)*C/(1-2*z)
        D=Y*(1-Y)+W*W
        if D<=0:return False
        T=(m-1)*G0+W*W/D
        return min(1-Y-abs(W),Y-abs(W),D*G0-W*W,4*T*(1-T)*D*D-W*W)>0
    start=max((1-g)/2,float((H+1)/(X+H+1)))
    end=float((1-gs**2)/2)
    for k in range(33):
        z=end-(end-start)*k/32
        if room(z):
            l=z;r=end
            for _ in range(20):
                y0=(l+r)/2
                if room(y0):l=y0
                else:r=y0
            peak=l
            break
    else:return
    if peak<=start:return
    for f in (.999,.993,.975,.94,.9):
        z=F(int(peak*f*65536),65536)
        if z>start:yield z


def search(pair):
    rows.Spread=Minimum
    d,n=pair
    h=choose(d,n)
    if h<4 or h>=n or 2*h>d:return None,'branch'
    vv=values(d,n,n,h)
    if not vv:return None,'values'
    X,g,p,cap=vv
    H=h if float(p)>h-.5 else h-1
    m0=min(n,int(float(1+(d-1)/(1+X/n))-1e-10))
    fail='empty'
    for a in ((H,2*h-1-H) if d<=100 else (H,)):
        for m in range(m0,max(h,m0-(2 if d<=100 else 1)),-1):
            for z in propose(d,n,h,X,g,p,a,m):
                t=(d,n,n,h,a,m,z)
                log=[]
                ans=rows.check_one(*t,log=log)
                if ans is not None:return t,'tight'
                fail=log[-1][0] if log else 'branch'
                if len(log)<2:break
                if d<=100 and fail in ('tight','absorb','deviation'):
                    for strategy in (finite_bridge_center,finite_bridge_gradient,finite_bridge_offset):
                        saved=rows.tight
                        rows.tight=strategy
                        try:
                            if rows.check_one(*t) is not None:return t,strategy.__name__
                        finally:rows.tight=saved
            if d>100:break
    return None,fail


def main(argv):
    from concurrent.futures import ProcessPoolExecutor
    from collections import Counter
    if not __debug__:raise RuntimeError("Do not use -O")
    _,targets,baseline_path,lo,hi,path,summary,workers=argv
    base=baseline(baseline_path)
    cells=[]
    for d,l,r in load_bands(targets):
        if not int(lo)<=d<=int(hi):continue
        for n in range(l,r+1):
            if not any(a<=n and (b is None or b>=n) for a,b in base[d]):
                cells.append((d,n))
    print('targets',len(cells),flush=True)
    data=[]
    status=Counter()
    with ProcessPoolExecutor(max_workers=int(workers)) as pool:
        for (d,n),(res,label) in zip(cells,pool.map(search,cells)):
            if res is not None:data.append(res)
            status[label]+=1
            if d<=100 or status.total()%50==0:
                print('row',d,n,'result',label,'certified',len(data),flush=True)
    print('counts',dict(status),flush=True)
    save(path,summary,data,base)


if __name__=='__main__':main(sys.argv)
