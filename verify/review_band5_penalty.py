"""Choose one variance loss parameter on the whole signed box."""
from sys import argv
from collections import Counter
from anchor_rational import F,hi
import review_band5_exact as pipeline

g=pipeline.g
stats=Counter()


def loss(B0,B1,y0,m,b,bp,U,Up,T,C,delta,l,h):
    assert 0<b<=bp and 0<U<=Up and T>Up*m and C>0 and l<=h
    L=F(1,4)-delta+B1*(1-y0)
    cross=2*h/(b if h>=0 else bp)
    data=m*Up*L/(b*T*(T-Up*m))
    return hi(max(F(0),cross+data+max(l*l,h*h)/(b*U)-y0*B0/(bp*C)))


def penalty(B0,B1,y0,y1,m,db,sh):
    stats['calls']+=1
    span=g.signed_gain.__self__.span
    if span is None:
        span=-g.Utop*sh,g.Utop*sh
    C=min(g.tup*g.ChiHi,g.chiN[1]**2/(4*g.stx))
    a=loss(B0,B1,y0,m,g.b,g.down_top,g.U,g.Utop,g.newT,C,g.defect,*span)
    stats['improved']+=int(a<db)
    return min(db,a)


def run(*args,**kwargs):
    assert not hasattr(g,'law_penalty')
    try:
        g.law_penalty=penalty
        print('signed common regression penalty',flush=True)
        return pipeline.run(*args,**kwargs)
    finally:
        del g.law_penalty
        print('regression penalty counts',stats,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[3:],n=int(argv[2]),r6=(argv[1]=='6')):raise SystemExit(1)
