"""Check the integer exchange bound against exact count atoms."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import floor
import universal_geom_exchange as source
from universal_geom_rotate import lattice_gain


checks=Counter()


def pair(B,n,x,A,atoms):
    # Evaluate the same signed support as the exchange example generator,
    # but compare a product of consecutive integers, not a distance bound.
    k=2*B-1-B/n
    mu=sum(p*i for (i,j),p in atoms.items())
    mu0=sum(p*j for (i,j),p in atoms.items())
    r=sum(p*i*(i-1) for (i,j),p in atoms.items())
    e=mu-B*x
    assert e>=0 and k>0
    q=source.partition(atoms,(mu+B*x)/2,(mu0-B*A)/2)
    signed=[]
    for (i,j),p in atoms.items():
        val=q[i,j] if i else Q(1)
        for sign in (-1,1):
            prob=p*(1+sign*val)/2
            assert prob>=0
            if prob:
                signed.append((i+j,i-(1-sign)//2,i,prob))
    def avg(f):
        return sum(p*f(N,H) for N,H,_,p in signed)
    T=n-A
    S=x+A
    W=mu+mu0-S
    v=e+r
    f=e/k
    Z=((1-B)*(T-x)-W)/k+f
    assert all(h>=0 for _,h,_,_ in signed)
    assert avg(lambda N,H:H*(H+1))==v
    assert avg(lambda N,H:(N-S)**2)==B*S*(1-S/n)
    cross=B*x*(1-S/n)+x*W+S*mu
    assert sum(p*i*h for _,h,i,p in signed)==v-e/2
    assert sum(p*i*N for N,h,i,p in signed)==cross
    bound=S*(mu-B*x/n-(1-B)/2)-(1-2*x)*W/2
    assert avg(lambda N,H:N*H)>=bound
    checks['pairs']+=1
    checks['nonbinary']+=int(r>0)
    base=max(0,floor(mu+mu0))
    samples=0
    for j in range(max(0,base-1),min(n,base+1)+1):
        l=2*j+1
        for t in sorted({0,1,l//2,l}):
            value=avg(lambda N,H:(N-j-t*H)*(N-j-1-t*H))
            top=B*S*(1-S/n)+(S-j)*(S-j-1)+(2*S-l)*W
            top+=Q(t*(t+l),2)*v-2*t*bound
            assert 0<=value<=top
            assert top==B*lattice_gain(n,T,x,1/B,Z,f,j,t)
            checks['integer tests']+=1
            for s in (-1,1):
                aug=top+s*s*(v+B*x)+s*l*mu-2*s*cross+2*s*t*(v-e/2)
                value=sum(p*(N-j-t*h-s*i)*(N-j-t*h-s*i-1)
                          for N,h,i,p in signed)
                assert 0<=value<=aug
                assert aug==B*lattice_gain(n,T,x,1/B,Z,f,j,t,s)
                checks['shifted tests']+=1
            samples+=1
    return int(r>0),samples


def corners():
    # Verify the separate convexity bound at interior rational points.
    for n in (20,29,44):
        box=((Q(5*n,8),Q(2*n,3)),(Q(1,7),Q(1,4)),(Q(1),Q(5,4)),
             (Q(2),Q(3)),(Q(1,50),Q(2,25)))
        for j in range(n//3,n//3+3):
            for t in (1,3,j,2*j+1):
                def gain(row):
                    return lattice_gain(n,*row,j,t)
                brute=max(map(gain,product(*box)))
                opt=[]
                for T,x in product(*box[:2]):
                    c=2*(n-j)-1+t-2*(T+(t-1)*x)
                    tg=t*(2*n-2*T-(t+2*j-1)*x)
                    Z=box[3][int(c<0)]
                    f=box[4][int(tg<c)]
                    opt.extend(gain((T,x,q,Z,f)) for q in box[2])
                assert max(opt)==brute
                for j0 in range(1,8):
                    r=Q(j0,8)
                    assert gain(tuple(a+r*(b-a) for a,b in box))<=brute
                    checks['box points']+=1


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    source.pair_check=pair
    source.main()
    corners()
    print('PASS',dict(checks))
