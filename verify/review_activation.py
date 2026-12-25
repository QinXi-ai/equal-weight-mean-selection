"""Rational support bounds for k-block exception sampling.

The input M is actual mass, not M/U.  The constants b, g and pi use
one of the certified failure rows R>=15.  See REVIEW_ACTIVATION_ZH.md.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

from review_local_mass import ceil, spec, up
from review_sign_verify import replay


@lru_cache(None)
def _h():
    path=Path(__file__).with_name("review_signs_128_v1.jsonl")
    data=replay(path,128)
    result=[0]
    for n in range(1,129):
        result.append(max(result[-1],data[n]))
    return result


def signs(n):
    # Baseline 2.8 applies simultaneously to two directions.
    assert n>=0
    if not n:
        return F(0)
    h=F('2.8')*up(n)
    if n<=128:
        h=min(h,F(_h()[n]))
    return h


def count_cost(weights,mu):
    """Upper sum |w_j| max(2,sqrt(mu_j)+5/4) for sum mu_j<=mu."""
    w=list(map(abs,weights))
    if mu==0 or not any(w):
        return F(0)
    a=up(mu/(4*sum(t*t for t in w)))
    return ceil(mu/(4*a)+sum(max(2*t,a*t*t+F(5,4)*t) for t in w))


def activation(k,P,a,b,j,shift=True):
    """Activation discrepancies before dividing by k.  Scores in [-a,b]."""
    mu=k*P
    if j==0:
        d=max(F(2),up(mu)+F(5,4))
        return ceil(d),ceil((a+b)*mu+max(a,b)*d)
    step=(a+b)/j
    d0=count_cost([F(1)]*(j+int(shift)),mu)
    left=[-a+i*step for i in range(j)]
    right=[v+step for v in left]
    if shift:
        lists=(left+[-a],left+[b],right+[-a],right+[b])
    else:
        lists=(left,right)
    d1=max(count_cost(w,mu) for w in lists)+step*mu/(1+int(shift))
    return d0,ceil(d1)


def pair_rate(k,L):
    # Uniformly shuffled full k-blocks and at most one shorter block.
    if L<=k:
        return F(1)
    B,s=divmod(L,k)
    return F(B*k*(k-1)+s*(s-1),L*(L-1))


def sample(R,M,j,k=5,shift=True,P=None):
    c=spec(R)
    assert R in (15,18,20,25,30) and 2<=k<=6 and 0<=M
    b,g,sig,pi=c['b'],c['g'],c['sig'],c['pair']
    if k*(1+sig)*c['tau']>1:
        return None
    if P is None:
        P=(1+sig)*M
    if P==0:
        return dict(L=0,B=0,load=F(0),U0=F(0),U1=F(0))
    assert P>0
    a=sig/g
    assert a<=1
    d0,d1=activation(k,P,a,F(1),j,shift)
    L=int((k*P+d0)//1)
    rho=pair_rate(k,L)
    load=ceil(max(pi/b**2,(k-1)*pi/(F('3.52')*b))/rho)
    if load>1:
        return None
    B=(L+k-1)//k
    h=signs(B)
    u=F(B,2)
    # Each auxiliary output has support in [-a,1].
    scalar=(1+a)*min(B,max(2+min(u,1),up(u)+F(5,4)))
    U0=ceil(d0/k+h+2-F(2,k))
    U1=ceil(d1/k+h+scalar)
    return dict(L=L,B=B,load=load,U0=U0,U1=U1)


def capacity(R):
    c=spec(R)
    b,sig,pi=c['b'],c['sig'],c['pair']
    a=pi/b
    # For actual b_* >= b and M<=.6 b_*/pi, bound (L+3)pi/b_*.
    assert 5*(1+sig)*c['tau']<=1
    V=3*(1+sig)
    rate=ceil(V+up(V*a)+F(17,4)*a)
    assert rate<min(4*b,F('3.52'))
    print('PASS capacity r >=',R,'actual M <= .6 b/pi',
          '(L+3)pi/b <=',rate,flush=True)
    return rate


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    for R in (15,18,20,25,30):
        capacity(R)
    for M in (10,15,20,25,30,35,39):
        options=[]
        for j in range(11):
            for k in range(3,7):
                v=sample(15,F(M),j,k)
                if v:
                    options.append((v['U0']+2*v['U1'],k,j,v))
        assert options
        _,k,j,v=min(options)
        print('PASS support r>=15 M<=',M,'k',k,'j',j,
              'L',v['L'],'blocks',v['B'],'per 1e5 upper',
              {i:-int((-v[i]*10**5)//1) for i in ('load','U0','U1')},flush=True)
