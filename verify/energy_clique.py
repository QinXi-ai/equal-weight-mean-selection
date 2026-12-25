"""Sufficient test using the sum of weighted squared norms. Exact fractions."""
from fractions import Fraction as F


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def criteria(k,y,z,l0):
    if not __debug__:raise RuntimeError('Run without -O')
    assert type(k)==int and k>=3 and type(l0)==int and l0>=2
    assert len(y)==len(z) and y and all(type(x)==F and x>0 for x in y)
    assert all(len(v)==len(z[0]) and all(type(t)==F for t in v)for v in z)
    cap=max(y)
    y=[x/cap for x in y]
    R2=sum((max(a*a for a in v) for v in zip(*z)), F(0))
    if R2>=1:return
    L=1-F(1,l0)
    A=1/((1-R2)*L)
    B=A/L
    D=4*A*R2
    if D>=1:return
    u=(B+4*A*A*R2)/(1-D)
    v=F(48,11)*(4*B*R2+D*D)/(1-D)**2
    if v>=1:return
    omega=u/(1-v)
    e=[dot(a,a) for a in z]
    Y=sum(y)
    E=dot(y,e)
    if min(y)==1:
        l=len(y)//k
        if l<l0 or omega*E>l:return
        gap=l-omega*E
    else:
        c=sorted([abs(1-omega*k*t) for x,t in zip(y,e) if x!=1],reverse=True)
        gap=Y-omega*k*E-l0*k-sum(c[:2])
        if gap<0:return
    return dict(R2=R2,Y=Y,E=E,L=L,A=A,B=B,D=D,u=u,v=v,omega=omega,gap=gap,l0=l0)


def proof(k,y,z):
    # Try the largest group size first, then smaller admissible sizes.
    lmax=int(sum(y)/max(y))//k
    for l0 in range(lmax,1,-1):
        if h:=criteria(k,y,z,l0):return h


def moments(k,y,z):
    """Prescribed marginals and conditional off-diagonal sums for one layer."""
    assert proof(k,y,z)
    d=[sum(t*x*(1-dot(q,v)) for j,(x,v) in enumerate(zip(y,z)) if j!=i)
       for i,(t,q) in enumerate(zip(y,z))]
    s=sum(d)/k/(k-1)
    p=[x/s/(k-1)for x in d]
    assert all(0<=v<=1 for v in p) and sum(p)==k
    return s,p
