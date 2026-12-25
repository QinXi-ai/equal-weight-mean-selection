"""Keep the mean-zero edge moment and finite k in the two-contrast estimates."""
from collections import Counter
from sys import argv
from anchor_rational import F,hi,lo,root,sqrt
import review_band6_partition as partition
import review_band6_chi as chi

g=partition.g
stats=Counter()


def edge(k,K,R,E,X,Blo,Bhi,qlo):
    assert 2<=k<=K and 0<R<F(1,2) and E>=0 and 0<X<F(1,2)
    a=1-X
    b=1-2*X
    minus=a-b*R
    plus=a+b*R
    q=X*(1+2*R)/(1+R)
    if not 0<=qlo<=Blo<=Bhi<=q<1:return F(10**6)
    ez=hi(E*a/(minus*(a+b*E/((K-1)*R))))
    if ez>=1:return F(10**6)
    scalar=hi((1-1/K)*(1-Blo/K)/(1-ez))
    ys=hi((1-1/K)*(1-Blo))
    dy=hi(ys*(q/(1-q)-qlo/(1-qlo))**2)
    ym=hi(ys*max(Bhi/(1-Bhi)-qlo/(1-qlo),q/(1-q)-Blo/(1-Blo))**2/k)
    x=min(X,(1+R)/(2*(1+2*R)))
    if 2*x*(1+R-x*(1+2*R))>1-Bhi/k:return F(10**6)
    mass=lo(k*(1-Bhi)/(1-Bhi/k))
    if mass<=4:return F(10**6)
    xpos=hi(scalar*((R/minus+R/plus)/2)**2+ym)
    mid=hi(scalar*((R/minus-R/plus)/2)**2)
    xe=hi(ez/(1-ez))
    power=mass*root(root(mass))
    best=F(10**6)
    for aa,bb,pp,cc,k0 in ((F(5,3),8,2,F(1,3),10),(F(9,5),7,2,F(9,20),10),
                            (F(3,2),F(43,5),F(9,5),F(1,5),12)):
        val=(aa+bb/power)*xpos+5*mid+pp*xe/mass
        best=min(best,max(val,dy*max(1,k0/k)/(cc*(1-4/mass))))
    return hi(best)


def ratio(la,high,k,R,E,X,m0,P,GL,G,z,B1,y0):
    stats['calls']+=1
    K=F((high*(g.tup-g.U*m0))//1)
    if K<k or not R:return F(10**6)
    width=g.cut*(1-g.fall*y0)*sqrt(max(B1,g.f0*g.f0))/g.H
    delta=max(0,g.etap-GL+width)
    X=min(X,hi(high*delta/(g.kap+2*delta)))
    if not X:return F(10**6)
    gap=max(0,1-g.down_top-G-width)
    kapmax=2*g.down_top-1-g.b*g.stx/g.chiN[1]**2
    qlo=lo(la*gap/(kapmax+2*gap)*(1-2*R)/(1-R))
    Blo=lo(max(qlo,k/g.chiN[1]**3-X*E/(k-1)))
    cg=sqrt(E*g.Utop*z*B1/((k-1)*g.H**2*P))
    num=max(0,g.etap-GL+2*cg)
    Bhi=min(X,hi(high*num/(g.kap+2*num)))
    result=edge(k,K,R,E,X,Blo,Bhi,qlo)
    if result<=1:stats['passed']+=1
    return result


def run(*args,maxsplit=4,diagnostic=False):
    assert not hasattr(g,'edge_ratio')
    try:
        g.edge_ratio=ratio
        if diagnostic:
            g.radius_bound=partition.radius
            try:return chi.probe(*args)
            finally:del g.radius_bound
        print('centred edge and finite k',flush=True)
        return partition.run(*args,maxsplit=maxsplit)
    finally:
        print('centred edge counts',stats,flush=True)
        del g.edge_ratio


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[2:],maxsplit=int(argv[1])):raise SystemExit(1)
