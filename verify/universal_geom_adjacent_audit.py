"""Independent exact checks for the shifted two-pair interpolation."""
from collections import Counter
from fractions import Fraction as F
from itertools import product


def test(p,v,d,mu,a,u,counts):
    j=p*(p-1)+v
    assert u>mu and (a+mu)*p>d
    neg=((u-mu)*p+d)/(a+u)
    pos=p-neg
    assert pos==((a+mu)*p-d)/(a+u)
    assert min(neg,pos)>0
    layers=[]
    indices=[]
    for amp,x,y in [(-a,neg,j*(u-mu)/(a+u)),(u,pos,j*(a+mu)/(a+u))]:
        top=1+y/x
        k=top//1
        assert k>=5
        indices.append(k)
        w0=(k+1-top)*x
        w1=x-w0
        assert min(w0,w1)>=0 and w0*(k-1)+w1*k==y
        layers.extend([(k,w0/k,amp),(k+1,w1/(k+1),amp)])
    assert sum(k*w for k,w,t in layers)==p
    assert sum(k*(k-1)*w for k,w,t in layers)==j
    assert sum(k*w*t for k,w,t in layers)==mu*p-d
    assert sum(k*(k-1)*w*t for k,w,t in layers)==mu*j
    slack=1-sum(w for _,w,_ in layers)
    def gap(i,r,z):
        A=(u-z)/(i*(i+1))+(a+z)/(r*(r+1))
        B=(u-z)/(i+1)+(a+z)/(r+1)
        C=F(1,r+1)-F(1,i+1)
        return a+u+A*j-2*B*p+2*C*d
    i,r=indices
    assert (a+u)*slack==gap(i,r,mu)
    # The correct floor maximises the convex reciprocal cost. Even
    # straddling an integer, checking all possible floors is valid.
    for ii,rr in product((i-1,i,i+1),(r-1,r,r+1)):
        current=gap(ii,rr,mu)
        assert current>=(a+u)*slack
        assert 3*current==2*gap(ii,rr,mu-F(1,20))+gap(ii,rr,mu+F(1,10))
        counts['floor and shift identities']+=1
    counts['profiles']+=1
    if slack<0:
        counts['negative slack']+=1
        return
    counts['nonnegative slack']+=1
    if len({k for k,w,t in layers if w})==4:
        counts['four distinct sizes']+=1


def main():
    counts=Counter()
    for m,h,v,d,mu,a,u in product([11,14,15,16,21],[-43,-28,5,21,46],
            [F(3,10),F(3,5),F(4,5)],[F(3,2),F(23,10)],
            [F(-1,20),F(0),F(1,40)],[F(7,2),F(41,10)],[F(5,2),F(29,10)]):
        test(m+F(h,100),v,d,mu,a,u,counts)
    assert min(counts['negative slack'],counts['four distinct sizes'])>0
    print('PASS',dict(counts))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    main()
