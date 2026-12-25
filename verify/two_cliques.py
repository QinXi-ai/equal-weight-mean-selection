"""Exact sufficient test for arbitrary low marginals via two fixed counts.

All decisions use fractions. Common square roots cancel in the tests.
"""
from fractions import Fraction as F


def proof(p,a,lam,k,l):
    """Return a witness for the support {0,k,l}, or None if inconclusive."""
    if not __debug__:raise RuntimeError("Run without -O")
    assert type(lam)==F and lam>0 and len(p)==len(a)
    assert 2<=k<l and all(type(x)==type(y)==F and 0<=y<=x<=1 for x,y in zip(p,a))
    pairs=[(x,y) for x,y in zip(p,a) if x]
    if len(pairs)<l:return None
    p,a=map(list,zip(*pairs))
    P=sum(p);S=sum(a)
    den=P*P-S*S
    if den<=0:return None
    y=[P*x-S*t for x,t in pairs]
    z=[P*t-S*x for x,t in pairs]
    Y=sum(y)
    if 2*max(y)>=Y:return None
    assert Y==den and sum(z)==0
    D=[lam*(u*(Y-u)+v*v)/den for u,v in zip(y,z)]
    T=sum(D)
    if T<=0:return None
    # Split the required first moments between both layers.
    m=[[((l-1)*x-d)/(l-k) for x,d in zip(p,D)],
       [(d-(k-1)*x)/(l-k) for x,d in zip(p,D)]]
    pi=[sum(v)/s for v,s in zip(m,[k,l])]
    if min(map(min,m))<0 or sum(pi)>1:return None
    out=[]
    for s,v,prob in zip((k,l),m,pi):
        if not prob:continue
        tau=prob*s*(s-1)/T
        delta=[((s-1)*x/tau-d)*den/lam/u for x,d,u in zip(v,D,y)]
        L=sum(u*w/(Y-2*u) for u,w in zip(y,delta))/(1+sum(u/(Y-2*u)for u in y))
        g=[(w-L)/(Y-2*u) for w,u in zip(delta,y)]
        assert sum(u*w for u,w in zip(y,g))==L
        r=[u*(1+w)for u,w in zip(y,g)]
        q=[u*w for u,w in zip(y,g)]
        if min(r)<=0:return None
        C=sum(r)/max(r)
        M=int(C)-int(max(r)!=min(r))
        R=max((t/x)**2 for x,t in zip(r,z))+max((t/x)**2 for x,t in zip(r,q))
        if s==2:
            if R>1:return None
        elif 2*M<3*s+1 or R>F(M-s-1,s*M-s-1):
            return None
        out.append((s,tau,r,z,q,M,R))
    assert sum(t[1]for t in out)==1
    assert all(sum(t[1]*t[4][i]for t in out)==0 for i in range(len(p)))
    return dict(scale=lam/den,marginals=m,mass=pi,empty=1-sum(pi),layers=out)


def verify(p,a,lam,k,l):
    rec=proof(p,a,lam,k,l)
    assert rec and min(p)>0
    I=range(len(p))
    def pair(t,i,j):
        s,tau,r,z,q,M,R=t
        return tau*rec['scale']*(r[i]*r[j]-z[i]*z[j]-q[i]*q[j])
    for i in I:
        for j in range(i):
            assert sum(pair(t,i,j)for t in rec['layers'])==lam*(p[i]*p[j]-a[i]*a[j])
        for t in rec['layers']:
            degree=sum(pair(t,i,j)for j in I if i!=j)
            assert degree==(t[0]-1)*rec['marginals'][int(t[0]==l)][i]
            assert all(pair(t,i,j)>=0 for j in I if i!=j)
    return rec


def low(target,n,b):
    alpha=1+b/n
    p=[b*x+(2*b-alpha)*x*x/(1-2*x) for x in target]
    a=[alpha*x-q for x,q in zip(target,p)]
    return p,a,1/alpha


def tests():
    if not __debug__:raise RuntimeError("Run without -O")
    # A rational contact at the envelope.
    from preceding import check_branch
    count=0
    for d,n,h in [(9,4,3),(12,5,4),(26,9,6),(19,12,4)]:
        b,hi=check_branch(d,n,h-1)
        assert hi==b
        t=F(h)/(d*b+h)
        for z in range(6):
            seeds=[((i*i+7*i+z)%11-5)*F(z,10000) for i in range(d)]
            v=[t+w-sum(seeds)/d for w in seeds]
            p,a,lam=low(v,n,b)
            rec=verify(p,a,lam,h-1,h)
            assert rec['empty']>=0
            if z==0:assert rec['empty']==0
            count+=1
    print('PASS two clique layers, exact marginal and pair sums',count,flush=True)


if __name__=='__main__':tests()
