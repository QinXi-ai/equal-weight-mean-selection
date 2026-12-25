"""Sufficient condition for exact low moments, several fixed cardinalities.

The caller chooses a count distribution on {0,2,...,n}. A weighted median
minimises the worst coefficient in the linear edge splitting. Fractions only.
"""
from fractions import Fraction as F
from two_cliques import low
import energy_clique


def exact_moments(p,a,lam):
    assert all(type(x)==type(u)==F and 0<=u<=x<=1 for x,u in zip(p,a))
    assert len(p)==len(a) and type(lam)==F and lam>0
    P=sum(p);S=sum(a)
    D=[lam*(x*(P-x)-t*(S-t)) for x,t in zip(p,a)]
    return P,sum(D),D


def three(P,T,h):
    """Mass on h-1, h, h+1 when it exists."""
    w=T-(2*h-1)*P+h*h
    e=P-h
    law={h-1:(w-e)/2,h:1-w,h+1:(w+e)/2}
    return law if min(law.values())>=0 else None


def median_split(law,P,T):
    """sum tau=1, sum tau*c=0, sum tau*c/(j-1)=-P/T."""
    tau={j:t*j*(j-1)/T for j,t in law.items() if j>1 and t}
    assert sum(tau.values())==1
    half=F(1,2)
    taken=0
    c={}
    for j in sorted(tau):
        v=min(half-taken,tau[j])
        c[j]=1-2*v/tau[j]
        taken+=v
    assert taken==half and sum(c[j]*t for j,t in tau.items())==0
    dev=-sum(c[j]*t/(j-1) for j,t in tau.items())
    return tau,({j:c[j]*P/(T*dev)for j in tau} if dev else None)


def proof(p,a,lam,n,law):
    if not __debug__:raise RuntimeError('Run without -O')
    if law is None:return
    P,T,D=exact_moments(p,a,lam)
    if T<=0:return
    assert min(p)>0
    assert all(type(j)==int and 0<=j<=n and j!=1 and w>=0 for j,w in law.items())
    assert sum(law.values())==1 and sum(j*w for j,w in law.items())==P
    assert sum(j*(j-1)*w for j,w in law.items())==T
    S=sum(a)
    y=[P*x-S*t for x,t in zip(p,a)]
    z=[P*t-S*x for x,t in zip(p,a)]
    Y=sum(y)
    assert Y==P*P-S*S and Y>0 and sum(z)==0 and min(y)>0
    if 2*max(y)>=Y:return
    tau,c=median_split(law,P,T)
    if c is None:
        if any(q*P!=T*x for q,x in zip(D,p)):return
        c={j:F(0) for j in tau}
    else:
        assert sum(tau[j]*c[j] for j in tau)==0
        assert sum(tau[j]*c[j]/(j-1) for j in tau)==-P/T
    delta=[(q-T*x/P)*Y/(lam*u) for q,x,u in zip(D,p,y)]
    L=sum(u*w/(Y-2*u) for u,w in zip(y,delta))/(1+sum(u/(Y-2*u)for u in y))
    g=[(w-L)/(Y-2*u) for w,u in zip(delta,y)]
    assert sum(u*w for u,w in zip(y,g))==L
    layers={}
    for j,t in tau.items():
        b=[u*v*c[j] for u,v in zip(y,g)]
        r=[u+v for u,v in zip(y,b)]
        if min(r)<=0:return
        M=int(sum(r)/max(r))-int(max(r)!=min(r))
        ratio=max((v/u)**2 for v,u in zip(z,r))+max((v/u)**2 for v,u in zip(b,r))
        if j==2:
            if ratio>1:return
        elif 2*M<3*j+1 or ratio>F(M-j-1,j*M-j-1):
            scores=[(v/u,w/u)for v,w,u in zip(z,b,r)]
            if not energy_clique.proof(j,r,scores):return
        layers[j]=(t*lam/Y,r,z,b,M,ratio)
    return dict(layers=layers,c=c,w=law,g=g)


def verify(p,a,lam,n,law):
    w=proof(p,a,lam,n,law)
    assert w
    I=range(len(p))
    U=[[F(0)for j in I]for i in I]
    for k,(scale,x,z,b,M,ratio) in w['layers'].items():
        degree=[]
        for i in I:
            s=F(0)
            for j in I:
                if i==j:continue
                t=scale*(x[i]*x[j]-z[i]*z[j]-b[i]*b[j])
                assert t>=0
                s+=t
                U[i][j]+=t
            degree.append(s)
            U[i][i]+=s/(k-1)
        assert sum(degree)==law[k]*k*(k-1)
    assert all(U[i][j]==(p[i] if i==j else lam*(p[i]*p[j]-a[i]*a[j]))for i in I for j in I)
    return w


def tests():
    from preceding import check_branch
    trials=0
    for d,n,h in [(9,4,3),(12,5,4),(26,9,6),(19,12,4)]:
        b,hi=check_branch(d,n,h-1)
        assert hi==b
        t=F(h)/(d*b+h)
        for z in range(4):
            v=[t+(i%5-2)*F(z,3000) for i in range(d)]
            p,a,lam=low(v,n,b)
            P,T,D=exact_moments(p,a,lam)
            j=int(P+F(1,2))
            law=three(P,T,j)
            if j==2:
                j=3
                law=three(P,T,j)
            assert law and min(law)>=2
            verify(p,a,lam,n,law)
            trials+=1
    print('PASS weighted median, exact layers and all signed pair sums',trials,flush=True)


if __name__=='__main__':tests()
