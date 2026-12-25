"""Exact short-circuit evaluator for the axis geometry. Only used in this process."""
from functools import lru_cache
from inspect import getclosurevars
from sys import argv
from anchor_rational import F,root
from review_band7_axis import g,sector


def faster(initial,check=False):
    """Build fresh caches for one fixed sector. Key all variable parameters."""
    @lru_cache(2048)
    def profile(B0,B1,tmin,tup,p0,p1,C,T,U,Utop,sig,emin):
        # Only the necessary lower limit amin depends on y0.
        raw=initial(B0,B1,F(0))
        args=getclosurevars(raw).nonlocals
        assert set(args)=={'B1','amin','c0','cells','scale','v0'}
        assert args['amin']==emin
        cells=tuple(args['cells'])
        if hasattr(g,'integer_profile'):cells=g.integer_profile(cells,B0,B1)
        return cells,args['c0'],args['scale'],args['v0']

    @lru_cache(8192)
    def adaptive(p0,p1,l,h,c0,vc):
        aa0=min(h,max(1,l))
        veff=p0+(1-p0)*((1-aa0)/(1+aa0))**2
        cc=F(5,4)+F(15,4)/(1+F(3,2)*veff)
        vc=max(vc,F(5,4)/(4*cc))
        return vc*c0,vc*cc

    @lru_cache(16384)
    def value(a,p,A,C):
        return A*(1+a)**2+C*(2*p+a-1)**2+F(5,4)*p*(1-p)

    def geometry(B0,B1,y0):
        cells,c0,scale,v0=profile(B0,B1,g.tmin,g.tup,g.ChiLo,g.ChiHi,g.C,
                                  g.T,g.U,g.Utop,g.sig,g.emin)
        amin=max(g.emin,2*y0/g.Scap-1)
        if check:reference=initial(B0,B1,y0)
        g.feed=[]
        def feasible(a,r,rmin,need):
            am=max(amin,root(4*g.J0*need/(1-v0/g.top_total))-1)
            pp=0
            high=g.quarter-g.defect+B1*(1-2*rmin)
            rhs=need*scale
            start=len(g.feed)
            for p0,p1,kl,vl,ku,vu,au,cc,vc,info in cells:
                floor=am
                if len(info)==16:
                    if r<info[14]:continue
                    floor=max(floor,info[15])
                    info=info[:14]
                if len(info)==14:
                    if rmin>info[13]:continue
                    info=info[:13]
                if info[-1]>high:continue
                l=max(floor,kl+rmin*vl)
                h=min(a,au,ku+r*vu)
                if l>h:continue
                A,C=adaptive(p0,p1,l,h,c0,vc)
                if (value(h,p1,A,C)>=rhs or value(h,p0,A,C)>=rhs or
                    value(l,p1,A,C)>=rhs or value(l,p0,A,C)>=rhs):
                    pp=max(pp,h)
                    g.feed.append(info+(l,h))
            if check:
                stop=len(g.feed)
                expect=reference(a,r,rmin,need)
                assert pp==expect and g.feed[start:stop]==g.feed[stop:]
                del g.feed[stop:]
            return pp
        return feasible

    def info():
        print('cache',profile.cache_info(),adaptive.cache_info(),value.cache_info())
    return geometry,info


def run(*args,check=False):
    old=g.geometry_slices
    try:
        g.geometry_slices,info=faster(old,check)
        ans=sector(*args)
        info()
        return ans
    finally:
        g.geometry_slices=old


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='check':
        ok=run(*argv[2:],check=True)
    else:
        ok=run(*argv[1:])
    if not ok:raise SystemExit(1)
