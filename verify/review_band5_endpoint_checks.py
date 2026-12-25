"""Check the denominator identity and the root bound using raw positive masses."""
from collections import Counter
from anchor_rational import F
from review_band5_endpoint import endpoint
from review_band5_signed_checks import verify as signed


def verify():
    stats=Counter()
    def check(T,U,H,kappa,a,A,Q,x,X,l,h,C,tags,I,J,Y,s):
        true=sum(tags[i]*(Y[i]+s)**2/(a*U+Y[i]) for i in J)
        cost=sum(tags[i]*(Y[i]+s)**2/(A*U+Y[i]) for i in I)
        assert true+cost<=Q+(T*s-Q)**2/(T*U*a-Q)
        for i in J:
            z=Y[i]+s
            den=H*kappa+2*(a*U-s+z)
            assert den>0 and tags[i]*den==a*U+Y[i]
            assert z*z/den==tags[i]*z*z/(a*U+Y[i])
            assert z*z/den<=true
            stats['labels']+=1
        for cutoff in (X*C,F(100)):
            cap=endpoint(x*T,X*T,x*U,X*U,x*a,A,X*H,X*kappa,X*Q,x*cost,l,h,cutoff)
            assert cap is not None and all(abs(Y[i]+s)<=cap for i in J)
            stats['ranges']+=1
            if cap<cutoff:stats['improved']+=1
        assert endpoint(T,T,U,U,a,a,H,kappa,Q,F(10**6),s,s,C) is None
    signed(individual=check)
    assert stats['labels']>10000 and stats['improved']>100
    print('PASS true reciprocal denominator and individual endpoint',dict(stats))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    verify()
