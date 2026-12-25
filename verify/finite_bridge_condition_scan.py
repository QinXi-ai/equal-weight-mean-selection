"""Screen a conditional binary decomposition of one exceptional coordinate."""
import sys
from fractions import Fraction as F
import numpy as np
from finite_bridge_sequence import parameters,shapes,propose


def calc(rec):
    d,n,h,H,m,z0,tool=rec
    X,g,ss,y,dy,w,dw=parameters(d,n,h,H,m)
    g,y,dy,w,dw=map(float,(g,y,dy,w,dw))
    def curve(xs):
        u=2*xs/(1-g)-1
        L=1-u*u/(1-2*xs)
        M=1+u-L
        return y*L+dy*M,w*L+dw*M
    return curve


def limit(rec,cert):
    d,n,h,H,m,z0,tool=rec
    curve=calc(rec)
    xs=np.linspace(float(z0),float(cert[-1][-1][0]),801)
    p,c=curve(xs)
    R=float(cert[3])
    D=p*(1-p)+c*c
    delta=(m-1)*R+c*c/D-(1+np.sqrt(np.maximum(0,1-(c/D)**2)))/2
    loss=R-c*c/D
    return xs,np.minimum.accumulate(loss),delta,p,c


def capacity(Y,W,x,m):
    P=Y+x[:,None]*W
    C=W[None,:]
    a=np.zeros(len(x))
    b=np.ones(len(x))*1.25
    for _ in range(22):
        beta=(a+b)*.5
        Q=beta[:,None]*C*C
        D=P*(1-P)+Q
        R=Q/D
        Rmax=R.max(axis=1)
        margin=(1+np.sqrt(np.maximum(0,1-Q/(D*D))))/2-R
        ok=((P>np.sqrt(Q))&(1-P>np.sqrt(Q))).all(axis=1)
        ok&=(margin.min(axis=1)>(m-2)*Rmax)
        a[ok]=beta[ok]
        b[~ok]=beta[~ok]
    return a


def test(d,n,verbose=False):
    file=1 if d<=100 else 2 if d<=512 else 3
    rec=next(x for x in shapes(f'finite_bridge_atomic_shapes_{file}.csv') if x[:2]==(d,n))
    cert=propose(rec)
    if cert is None:return
    xs,loss,delta,p,c=limit(rec,cert)
    m=rec[4]
    curve=calc(rec)
    Y,W=curve(np.linspace(1e-6,float(rec[5]),513))
    x0=c/(1-p)
    x1=-c/p
    A0=capacity(Y,W,x0,m)
    A1=capacity(Y,W,x1,m)
    gain=(1-p)*A0+p*A1-1-c*c/(p*(1-p))
    if verbose:
        for i in range(0,len(xs),100):
            print(*[round(float(t[i]),6) for t in (xs,loss,delta,p,c,x0,x1,A0,A1,gain)],flush=True)
    def stop(mask):
        bad=np.flatnonzero(~mask)
        return round(float(xs[max(0,bad[0]-1) if len(bad) else -1]),6)
    print(d,n,round(float(rec[5]),6),stop(delta<0),stop(delta<loss),stop(gain>0),
          stop((delta<0)|((delta<loss)&(gain>0))),flush=True)


if __name__=='__main__':
    for row in sys.argv[1:]:
        if row.startswith('--'):continue
        d,n=map(int,row.split(','))
        test(d,n,'--verbose' in sys.argv)
