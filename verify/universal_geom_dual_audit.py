"""Independent Fraction identities for two marked labels and the remaining tail.

These finite algebra checks do not replace the per-box layer verifier.
No search module or interval arithmetic is used here.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product


def nu(s):
    j=s//1
    return j*(2*s-j-1)


def test(d,n,k,free,counts):
    b=F(d+1-n,d)
    beta=b/n
    def g(y):return (1-b-(1-beta)*y)/(1-2*y)
    def q(y):return y*(1-g(y))
    def edge(y,w):return y*w*(1-beta-g(y)-g(w))
    z=F(k,72)
    x=F(118+k,500)
    t=F(2*n,3*d)-F(k,1500)
    vals=[t+F(i,128) for i in range(-4,5)]+[t]*(d-11)
    assert len(vals)==d-2 and z<min(vals)<=max(vals)<x
    T=sum(vals)
    H=sum(y*g(y) for y in vals)
    D=H-b*(1-T/n)
    P=sum(map(q,vals))
    J=P*(T-1)-T*D
    # Work with distinct values for label-wise equalities, retaining all
    # multiplicities in sums. Repeated t has several distinct labels.
    ys=set(vals)
    row={y:sum(edge(y,w) for w in vals)-edge(y,y) for y in ys}
    assert sum(row[y] for y in vals)==J
    Tall=T+x+z
    Hall=H+x*g(x)+z*g(z)
    Pall=Tall-Hall
    Dall=Hall-b*(1-Tall/n)
    Vall=b*Tall*(1-Tall/n)-Hall**2
    Jall=Pall*(Pall-1)+Vall
    qz,qx,r=q(z),q(x),edge(z,x)
    assert Jall==J+2*r+2*sum(edge(y,z)+edge(y,x) for y in vals)
    w=[1-qz-qx+r,qz-r,qx-r,r]
    assert min(w)>=0 and sum(w)==1 and w[0]>0
    def mark(y,u):
        den=1-g(y)
        alpha=u*(1-beta-g(y)-g(u))/den
        assert q(y)*alpha==r and 0<=alpha<1
        p=sum(v*(1-beta-g(y)-g(v))/den for v in vals)
        m=(J/den-(T-1)*p)/T
        assert m==((T-1)*(g(y)+beta)-D)/den
        delta=1-q(y)-(beta*(Tall-y)+g(y)*(Hall-y*g(y)))/den
        assert p+1+alpha==Pall+delta
        return delta,m,alpha
    dz,mz,az=mark(z,x)
    dx,mx,ax=mark(x,z)
    d11=F(free,9)
    m11=F(3*free-2,5)
    offsets=[(dz-az*d11)/(1-az),(dx-ax*d11)/(1-ax),d11]
    ms=[(mz-az*m11)/(1-az),(mx-ax*m11)/(1-ax),m11]
    S=[Pall+delta for delta in offsets]
    ps=[s-ell for s,ell in zip(S,[1,1,2])]
    js=list(map(nu,ps))
    assert min(ps)>4
    def mix(f):return sum(w[i+1]*f(i) for i in range(3))
    # Compute the 00 moments from unmarked totals, then reconstruct
    # them a second time using the full conditional variance.
    p0=(P-mix(lambda i:ps[i]))/w[0]
    j0=(J-mix(lambda i:js[i]))/w[0]
    c=mix(lambda i:offsets[i])
    cost=mix(lambda i:js[i]+ps[i]-ps[i]**2+offsets[i]**2)
    assert p0==Pall-c/w[0]
    assert j0+p0-p0**2==(Vall-cost-c**2/w[0])/w[0]
    assert j0>0 and p0>4
    mu=-mix(lambda i:ms[i]*js[i]/ps[i])/(w[0]*j0)
    d0=(D+mix(lambda i:ms[i]))/w[0]+mu*p0
    correction=mix(lambda i:ms[i]*(1-js[i]*p0/(ps[i]*j0)))
    xi=correction-z*(g(z)+beta)-x*(g(x)+beta)
    assert w[0]*d0==Dall+xi
    assert w[0]*j0+mix(lambda i:nu(S[i]))==Jall
    assert w[0]*p0+mix(lambda i:S[i])==Pall
    for a,h,f,s in [(1,-2,F(1,3),3),(-2,3,F(-5,7),-2),(0,1,-1,F(1,2))]:
        assert w[0]*(a+h*p0+f*j0+s*d0)==(
            a+h*Pall+f*Jall+s*Dall+s*xi-mix(lambda i:a+h*S[i]+f*nu(S[i])))
        counts['joint identities']+=1
    # Directly test each first and second moment using the raw tilted
    # edge function, including pairs involving either mark.
    h={y:H/T-g(y) for y in ys}
    f=lambda y:y/(T-2*y)
    c=sum(f(y)*h[y] for y in vals)/(1+sum(f(y) for y in vals))
    slope={y:(h[y]-c)/(1-2*y/T) for y in ys}
    def tilt(y,u):return y*u*(slope[y]+slope[u])
    for y in ys:
        diff=sum(tilt(y,u) for u in vals)-tilt(y,y)
        cond=[(p*row[y]+m*diff)/J for p,m in zip(ps,ms)]
        none=(p0*row[y]+(mu*p0-d0)*diff)/J
        assert w[0]*none+mix(lambda i:cond[i])==q(y)
        assert w[1]*cond[0]+w[3]*cond[2]==edge(y,z)
        assert w[2]*cond[1]+w[3]*cond[2]==edge(y,x)
        counts['first and marked pairs']+=3
        for u in ys:
            if y==u and u!=t:continue
            base,sl=edge(y,u),tilt(y,u)
            assert w[0]*j0*(base+mu*sl)+mix(
                lambda i:js[i]*(base+ms[i]*sl/ps[i]))==J*base
            counts['unmarked pairs']+=1
    kappa=2*b-1-beta
    mean=Tall/d
    loss=lambda y:kappa*(y-mean)**2/((1-2*mean)**2*(1-2*y))
    paid=kappa*(x+z-2*mean)**2/((1-2*mean)**2*(d-2-2*T))
    assert paid==(d-2)*loss(T/(d-2))
    assert T*g(T/(d-2))-H==Tall*g(mean)-Hall-loss(z)-loss(x)-paid
    counts['profiles']+=1
    if not qz:counts['zero minimum']+=1
    if g(x)<0:counts['negative g on maximum']+=1


def main():
    counts=Counter()
    for (d,n),k,free in product([(74,20),(79,21),(84,22),(89,23),
                                 (94,24),(110,27),(121,29)],range(8),[-1,1]):
        test(d,n,k,free,counts)
    assert min(counts['zero minimum'],counts['negative g on maximum'])>0
    print('PASS',dict(counts))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    main()
