"""Exact branch lookup for the finite selection envelope.

The branch label p is j+1 in the manuscript.  We assign p=1 to the
scalar branch and use p=0 solely for the trivial one-example problem.
The search uses integer differences of a polynomial of degree five.
No certificate data, optimiser, or floating point comparison is needed.
"""
from dataclasses import dataclass
from fractions import Fraction
from math import comb, gcd, isqrt


def sign(x):
    return int(x>0)-int(x<0)


def compare(a,b):
    """Sign of a-b for a,b given by (integer - sqrt(integer))/integer."""
    i,q,j=a
    k,r,l=b
    assert min(q,r)>=0 and min(j,l)>0
    t=i*l-k*j
    if t<0:return -compare(b,a)
    # The sign of (t + sqrt(v)) - sqrt(w) is unchanged by squaring.
    v,w=r*j*j,q*l*l
    u=t*t+v-w
    if u>0:return 1
    if not u:return int(t!=0 and v!=0)
    return sign(4*t*t*v-u*u)


def branch(d,n,p):
    """Return the radical triple for the original variance-normalised value."""
    if n==1:
        assert p==0
        return 1,0,1
    if p==1:return 1,0,2*n-1
    assert 2<=p<=min(n,d//2)
    A,D=d-p,d-2*p+1
    return p*(2*A*n-D),p*D*(4*A*n*(n-p)+p*D),2*d*(p-1)*n*n


def radical_text(value):
    a,q,c=value
    t=isqrt(q)
    if t*t==q:return str(Fraction(a-t,c))
    g=gcd(a,c)
    if q%(g*g)==0:a,q,c=a//g,q//(g*g),c//g
    return f'({a} - sqrt({q}))/{c}'


def enclosure(value,places):
    """Closed interval of width at most 10^(-places), by integer square root."""
    if not 0<=places<=2000:raise ValueError('invalid precision')
    a,q,c=value
    scale=10**places
    t=isqrt(q*scale*scale)
    high=(a*scale-t)//c
    low=high-int((a*scale-t)%c==0 and t*t<q*scale*scale)
    if t*t==q*scale*scale and (a*scale-t)%c==0:return low,low
    return low,low+1


def decimal(i,k):
    if not k:return str(i)
    v=str(i).zfill(k+1)
    return v[:-k]+'.'+v[-k:]


def onset(n):
    """Threshold dimension, with its last competing branch for n>=3."""
    if not isinstance(n,int) or n<2:raise ValueError('onset requires n>=2')
    if n==2:return 3,1
    p=(n+1+isqrt(n))//2
    return n+p+isqrt((n-1)*p*(n-p)-1),p


def coefficients(d,n):
    """Coefficients, in increasing degree, of the adjacent resultant."""
    return (n*n*d*(d-1)**2,
            n*n*(-7*d*d+12*d-5)+2*n*(d-1)**2,
            n*n*(15*d-14)+n*(2*d*d-14*d+12)+2*d-2,
            -n*n*(4*d+5)+n*(14-6*d)+2*d-6,
            8*n*n+4*n*(d-1),
            4-8*n)


def evaluate(coef,x):
    y=0
    for a in reversed(coef):y=y*x+a
    return y


def differences(coef):
    return tuple(sum(comb(j,i)*coef[j] for j in range(i+1,len(coef)))
                 for i in range(len(coef)-1))


def signs(coef,left,right):
    """Maximal constant-sign integer intervals for a fixed-degree polynomial."""
    if left>right:return []
    if left==right or len(coef)==1:return [(left,right,sign(evaluate(coef,left)))]
    cuts={left,right+1}
    for a,b,s in signs(differences(coef),left,right-1):
        if not s:continue
        # s*P increases strictly from a through b+1.
        if s*evaluate(coef,a)>0 or s*evaluate(coef,b+1)<0:continue
        l,h=a,b+1
        while l<h:
            m=(l+h)//2
            if s*evaluate(coef,m)>=0:h=m
            else:l=m+1
        cuts.add(l)
        if not evaluate(coef,l):cuts.add(l+1)
    sub=sorted(cuts)
    out=[]
    for a,b in zip(sub,sub[1:]):
        s=sign(evaluate(coef,a))
        if out and out[-1][2]==s:out[-1]=(out[-1][0],b-1,s)
        else:out.append((a,b-1,s))
    return out


def slopes(d,n):
    """All signs of X_(p+1)-X_p, grouped on the integer p axis."""
    last=min(n,d//2)-1
    if last<1:return []
    top=min(d//3,last)
    runs=signs(coefficients(d,n),1,top)
    if top<last:
        if runs[-1][2]==-1:runs[-1]=(runs[-1][0],last,-1)
        else:runs.append((top+1,last,-1))
    return runs


def candidates(d,n):
    if n==1:return [0]
    if d<4:return [1]
    # Each rising or falling run attains its maximum at an endpoint.
    # The polynomial has at most five zeros, so an exact plateau is short.
    opts=set()
    for l,h,s in slopes(d,n):
        if s==0:
            assert h-l<5
            opts.update(range(l,h+2))
        else:opts.add(h+1 if s>0 else l)
    return sorted(opts)


@dataclass(frozen=True)
class Answer:
    value:tuple
    winners:tuple


def solve(d,n):
    if type(d)!=int or type(n)!=int or min(d,n)<1:
        raise ValueError('d and n must be positive integers')
    best=None
    for p in candidates(d,n):
        u=branch(d,n,p)
        test=1 if best is None else compare(u,best)
        if test>0:best,winners=u,[p]
        elif test==0:winners.append(p)
    return Answer(best,tuple(winners))


def main():
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('d',type=int)
    cli.add_argument('n',type=int)
    cli.add_argument('--places',type=int,default=16)
    cli.add_argument('--trace',action='store_true')
    args=cli.parse_args()
    d,n=args.d,args.n
    answer=solve(d,n)
    print('E',d,n,'=',radical_text(answer.value))
    print('p =',*answer.winners)
    print('interval',*[decimal(x,args.places) for x in enclosure(answer.value,args.places)])
    if n>1:
        dim,p=onset(n)
        print('regular simplex from d =',dim,'limiting competitor p =',p)
    if args.trace:
        print('adjacent differences',slopes(d,n))
        print('candidates',candidates(d,n))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    main()
