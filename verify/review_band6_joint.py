"""Positive lower diagonal bounds for joint regression and beta/b=1/n."""
from sys import argv
from anchor_rational import F,lo,hi,root
import review_band6_bins as bins
import review_axis_latent as latent

g=bins.g


def rectangles(m,c,e,G,GL,lower):
    beta=g.beta
    a=1-beta*m
    d=1-e
    det=a*d-beta*c*c
    if min(a,d,det)<=0 or beta*m+e>=1:return None
    cn=min(c,max(0,-lower)*m)
    den=g.b*det
    low=den/g.down_top
    x=g.b*g.stx/g.chiN[1]**2
    z=min(g.b*g.stz/g.chiN[0]**2,beta)
    sig0=lo(g.H*g.stx/(g.chiN[1]**2*g.ChiHi))
    sig0=min(sig0,g.sig)
    GL=max(-G,min(GL,G))
    assert 0<x<=z<=beta and 0<low<=min(a,d)
    def rect(l,h,u,v):
        assert l<=h and u<=v
        return tuple((i,j) for i in (l,h) for j in (u,v))
    def combined(L,H):
        r0=det+min(-H*cn,L*c)
        r1=d+max(H*c,-L*cn)
        s0=-z*cn+min(L*low,L*a)
        s1=z*c+max(H*low,H*a)
        return rect(min(x*r0,z*r0),max(x*r1,z*r1),s0,s1)
    ranges=(rect(low,d,-cn,c),rect(-z*cn,z*c,low,a),
            combined(GL,G),combined(-g.sig,-sig0))
    return den,ranges


def regression(m,c,e,G,GL,lower):
    data=rectangles(m,c,e,G,GL,lower)
    if not data:return None
    den,ranges=data
    def apply(bound):
        Q,W,E,EA=tuple(hi(max(bound(r,s) for r,s in x)/den) for x in ranges)
        return Q,W,min(E,hi(g.beta*Q+G*W)),min(EA,hi(g.beta*Q+g.sig*W))
    return apply


def run(*args):
    old=latent.regression
    try:
        latent.regression=regression
        return bins.run(*args)
    finally:
        latent.regression=old


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if not run(*argv[1:]):raise SystemExit(1)
