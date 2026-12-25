"""Numerical eligibility of a high prototype at a prescribed radial scale."""
import sys
from finite_bridge_single_scan import support,source
from finite_bridge_pad_cov import basics
from finite_bridge_slide import hints


def variant(rec,z,t,add,scale):
    d,n,h=rec[:3]
    m=n+add
    S,F=basics(d,n,h,m)
    X=F(z)*scale
    p=X[0]
    c=S@X
    D=p*(1-p)+c@c
    if D<=0 or p>=1 or p<=0:return
    return (m,n,t,S,F,p,c,D)


def run(d,n,level=7):
    rec=source(d,n)
    z=float(hints()[d,n])
    t=float(rec[5])
    print(d,n,round(t,6),z,flush=True)
    for delta in (0.,-.02,-.04,-.06,.01,.02,.03):
        y=t+delta
        if y>=z:continue
        score=[]
        for scale in [1.,1.03,1.08,1.15,1.25,1.4,1.6]:
            best=0
            for frac in [.38,.44,.50,.56,.62,.70,.8,1.,1.3]:
                add=round(frac*n)
                if n+add>=d:continue
                info=variant(rec,z,y,add,scale)
                if not info:continue
                k=next((k for k in range(1,level+1) if not support(info,k)),level+1)-1
                best=max(k,best)
                if best==level:break
            score.append(best)
        print(delta,*score,flush=True)


if __name__=='__main__':
    for item in sys.argv[1:]:run(*map(int,item.split(',')))
