"""Suggest rotated high-group regressions. No proof decisions in this file."""
import sys
import numpy as np
from finite_bridge_turn_scan import family


def batch(pair,n,limit=12):
    p,c=pair
    q=1-p
    D=np.maximum(1e-11,p*q+c*c)
    R=c*c/D
    margin=(1+np.sqrt(np.maximum(0,1-(c/D)**2)))/2-R
    Rmax=np.maximum.accumulate(R,axis=1)
    physical=np.minimum.accumulate((np.abs(c)<p)&(np.abs(c)<q),axis=1)
    delta=(n-1)*Rmax-np.minimum.accumulate(margin,axis=1)
    good=physical&(delta < -5e-5)
    rows=np.arange(len(p))
    j=np.maximum(0,good.sum(axis=1)-1)
    cols=np.arange(p.shape[1])[None,:]
    high=cols>=j[:,None]
    Q=np.maximum.accumulate(high*R,axis=1)
    P=np.maximum.accumulate(high*p*c/D,axis=1)
    loss=Rmax-Q
    K=np.maximum(1,np.ceil((delta+5e-5)/np.maximum(loss,1.e-10)))
    sparse=K*q[rows,j,None]<=1
    width=np.where(sparse,np.minimum(2,K),K)
    legal=(K<=limit)&(K*Q<=.5)&(c[rows,j,None]>0)&(c>0)
    positive=(width*P+.04)*c[rows,j,None] < q[rows,j,None]*(1-K*Q)
    good2=physical&(good|(high&legal&positive))
    tops=np.minimum.accumulate(good2,axis=1).sum(axis=1)
    return tops,j


def options(d,n,limit=12,steps=460):
    fun=family(d,n)
    Y=np.linspace(1.e-9,n/(d+1),steps)
    ell=d*(n-1)*(1+(d+1-n)/(d*n))/(n*(d-1))
    tf=np.sqrt(n*(1-ell))
    t,r,w=np.meshgrid(tf*np.linspace(.36,1.65,16),np.linspace(-.38,.07,7),
                      np.array([-.003,0.,.003]))
    t,r,w=(v.reshape(-1,1) for v in (t,r,w))
    data=[]
    for f in (1.,.53,.25,1.75):
        groups=fun(Y,t,r,f,w)
        high,first=batch(groups[0],n,limit)
        low,second=batch(groups[1],n,limit)
        both=np.minimum(high,low)
        for i in np.argsort(-both)[:12]:
            j=both[i]-1
            if j<1:continue
            data.append(tuple(map(float,(Y[j],t[i,0],r[i,0],f,w[i,0],Y[first[i]],Y[second[i]]))))
    return sorted(data,reverse=True)


if __name__=='__main__':
    for cell in sys.argv[1:]:
        d,n=map(int,cell.split(','))
        rows=options(d,n)
        print(d,n,len(rows),[round(v,6) for v in rows[0]] if rows else None,flush=True)
