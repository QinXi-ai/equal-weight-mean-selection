"""Use failure of the water criterion to control the tail dispersion.

This is an optional refinement of universal_geom_guard.Guard. The cap
argument always refers to the largest tail target, not an arbitrary one.
"""
from fractions import Fraction as F
from functools import lru_cache

from universal_geom_guard import (Guard as BasicGuard, SCALE, down, sqrt_up,
                                  upper_error, choose, X_interval)
from outward import I


def root_advance(start, quadratics):
    """Lower bound s if some upward quadratic must be positive at s>start."""
    result = None
    for a,b,c in quadratics:
        assert a > 0
        if (a*start+b)*start+c > 0:
            return start
        disc = b*b-4*a*c
        r = down((sqrt_up(disc)-F(1,SCALE)-b)/(2*a))
        result = r if result is None else min(result,r)
    return max(start,result)


class Guard(BasicGuard):
    def __init__(self,d,n,X):
        super().__init__(d,n,X)
        b = self.bb = max(self.lam,F(d+1-n,d))
        self.k = 2*b-1-b/n
        self.e = e = 1-b
        self.rj = 1/(b*(1-1/(2*b*n-1)**2))
        self.terms = self.water_polys()
        self.coarse = max(root_advance(F(0),[(h,j+n*e,k)]) for h,j,k in self.terms)
        self.water_bounds = lru_cache(512)(self._water_bounds)

    def water_polys(self):
        return [(self.rj,2*self.e*self.rj,self.e**2*self.rj-self.bb)]

    def g(self,x):
        return self.e-self.k*x/(1-2*x)

    def _water_bounds(self,a,c,u,extra=()):
        d,n,e,k = self.d,self.n,self.e,self.k
        gu = self.g(u)
        if self.coarse+gu < 0:
            return None
        l,r = max(F(0), n-c),min(d*u,n-a)
        if l>r:
            return ()
        # The high target is now the anchor alone. T lies in [l,r].
        gmin,gmax = self.g(r/d),self.g(l/d)
        if gmax<=0:
            return ()
        gmin = max(F(0),gmin)
        mid = (l+r)/(2*d)
        slope = self.g(mid)-k*mid/(1-2*mid)**2
        W = max(d*mid*self.g(mid)+slope*(T-d*mid) for T in (l,r))
        chord = max(-e*gu*T for T in (l,r))
        terms = [*self.terms,*extra]
        stop = max(root_advance(self.coarse,[
            (A+h,A*(e+gu)+j,k0+chord) for A in (a,c)]) for h,j,k0 in terms)
        y = min(gmax,max(gmin,(e-gu)/2))
        intercept = max(T*y*(e-gu-y) for T in (l,r))
        stop = max(root_advance(stop,[
            (A+h,A*(2*gmax+gu-e)+j,k0+intercept) for A in (a,c)]) for h,j,k0 in terms)
        if W<=a*stop:
            return ()
        # Dispersion of the d targets and the normalized total e/kappa_B.
        var = (W-a*stop)*(1-2*l/d)**2/k
        ehi = (e*r-a*stop)/k
        if ehi<0:
            return ()
        return l,r,var,ehi

    def dispersion_info(self,a,c,z,u):
        return self.water_bounds(a,c,u)

    def improve_moments(self,l,u,var,ehi,total,v2):
        return total,v2

    def spread(self,a,c,z,u):
        d,n = self.d,self.n
        if not (n<d and a>=2 and 0<z<=u<F(1,2)):
            return None
        info = self.dispersion_info(a,c,z,u)
        if info is None:
            return None
        if not info:
            return 'water'
        l,r,var,ehi = info
        l = max(l,z)
        if l>r:
            return 'capacity'
        gap = max(F(0),z-r/d)
        if var < gap*gap*d/(d-1):
            return 'one-outlier'
        # Restore the loss discarded in (35) of FINITE_BRIDGE_ZH.md.
        den = d-n+1+2*(n-1)*u-2*l
        if den<=0:
            return None
        loss = max(F(0), min(T*(z-T/d) for T in (l,r))-var)
        total = max(F(0),((1-F(n-1,d))*l*l-(n-1)*var)/den)
        if total>ehi:
            return 'aggregate'
        v2 = u*u*ehi/(1-2*u)-total*total/d
        total,v2 = self.improve_moments(l,u,var,ehi,total,v2)
        if total>ehi:
            return 'aggregate'
        if v2<0:
            return 'aggregate'
        extra = max(F(0),gap*total-sqrt_up(var*v2))
        rhs = min(x*(l-(n-1)*x) for x in (z,u))+loss+2*extra
        q = 1/self.lam
        eu = upper_error(n,q,a,z,u)
        if rhs*(2-F(1,n)-q)>den*eu:
            return 'spread-repeats'
        return self.additional(a,c,z,u,rhs,den)

    def additional(self,a,c,z,u,rhs,den):
        return None

    def exchange(self,a,c,z):
        mode = super().exchange(a,c,z)
        if mode or a<2 or self.n>=self.d:
            return mode
        u = 1/(4*self.lam-1/a)
        if u>=F(1,2):
            return None
        l,r = z,u
        for _ in range(8):
            mid = (l+r)/2
            if upper_error(self.n,1/self.lam,a,mid,r)<0:
                r = mid
            else:
                l = mid
        u = r
        if (c-a)*8>self.n:
            return self.spread(a,c,z,u)
        # Split only the tail boxes which remain undecided.
        depth = (6 if (c-a)*512<=self.n else
                 4 if (c-a)*128<=self.n else 2)
        stack = [(z,u,depth)]
        while stack:
            l,r,j = stack.pop()
            if self.spread(a,c,l,r) or self.repeat(a,c,l,r):
                continue
            if not j:
                return None
            m = (l+r)/2
            stack.extend(((m,r,j-1),(l,m,j-1)))
        return 'spread'

    def certify(self,z,depth=14,trace=None):
        return super().certify(z,depth,trace)


def test(d,n,z):
    h = choose(d,n)
    X = I(d+1-n) if h==n else X_interval(d,h,F(1,n))
    assert X>=d+1-n
    g = Guard(d,n,X)
    trace = []
    mode = g.certify(z,trace=trace)
    print(d,n,z,h,mode,dict(g.stats),
          [(float(a),float(c)) for tag,a,c in trace if tag=='fail'],flush=True)


if __name__ == '__main__':
    import sys
    if not __debug__:
        raise RuntimeError('Do not use -O')
    args = sys.argv[1:]
    if args:
        test(int(args[0]),int(args[1]),F(args[2]))
    else:
        for d,n,z in ((68,22,'0.298'),(100,29,'0.2655'),(300,58,'0.205'),
                      (300,60,'0.192'),(512,87,'0.160'),(512,86,'0.153')):
            test(d,n,F(z))
