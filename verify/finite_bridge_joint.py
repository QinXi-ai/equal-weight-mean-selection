"""Optimize the water dispersion majorant before applying count separation."""
from fractions import Fraction as F
import sys
from finite_bridge_atomic import Guard as Atomic, I, X_interval, choose
from universal_geom_spread import root_advance


class Guard(Atomic):
    def second_high(self,a,c,u):
        # Conditional on the largest tail being high, the true threshold
        # is at most u and the other d-1 tails contain every low target.
        m=self.d-1
        S=max(F(0),self.n-c-u)
        if m*u<S:return True
        if self.theta>=u:return True
        t=min(self.theta,S/m)
        n=self.n
        return (self.test(F(0),t,m*u-S,n*u,n+m*u-S) and
                self.test(t,self.theta,F(m),F(n),F(m)))

    def dispersion_info(self,a,c,z,u):
        old=super().dispersion_info(a,c,z,u)
        if old is not None:return old
        lo=max(F(0),self.n-c,z)
        hi=min(self.d*u,self.n-a)
        if lo>hi:return ()
        # Several high targets: bound the clipped water moment first,
        # then undo clipping at the maximal allowed tail.
        coarse=self.coarse
        Z=(self.e*hi-a*coarse)/self.k
        single=self.second_high(a,c,u)
        if single:
            coarse=max(coarse,-self.g(z))
            Z=(self.e*hi-a*coarse)/self.k
        else:
            ratio=self.k*u/((1-2*u)*(self.e+coarse))
            Z*=max(F(1),ratio)
        Z=min(Z,hi*u/(1-2*u))
        if Z<lo*lo/(self.d-2*lo):return ()
        T=max(lo,min(hi,self.d*u/2))
        var=min(T*(u-T/self.d),
                (Z-lo*lo/(self.d-2*lo))*(1-2*lo/self.d)**2)
        if not single:return lo,hi,var,Z
        return self.optimize(a,c,u,(),lo,hi,var,Z,coarse)

    def _water_bounds(self,a,c,u,extra=()):
        info=super()._water_bounds(a,c,u,extra)
        if not info:return info
        return self.optimize(a,c,u,extra,*info,(self.e*info[1]-self.k*info[3])/a)

    def optimize(self,a,c,u,extra,lo,hi,var,Z,stop):
        n,d,k,e=self.n,self.d,self.k,self.e
        K=e-self.g(u)
        T=(lo+hi)/2
        terms=(*self.terms,*extra)
        for trial in range(4):
            # Pick an arbitrary tangent point suggested by a two-point law.
            den=d*u-(T+2*Z)*(1-2*u)
            if den<=0:break
            t=max(F(0),min(T/d,(u*T-Z*(1-2*u))/den))
            t=F(round(t*65536),65536)
            g=self.g(t)
            h=t*g
            slope=g-k*t/(1-2*t)**2
            def q(A,i,j,r):
                return (A+i,(2*g-K)*A+j,
                        r+(K*slope-g*g)*(n-A)+K*d*(h-slope*t))
            new=max(root_advance(stop,[q(A,*p) for A in (a,c)]) for p in terms)
            if new<=stop:break
            stop=new
            Z=min(Z,(e*hi-a*stop)/k)
            if Z<lo*lo/(d-2*lo):return ()
            var=min(var,(Z-lo*lo/(d-2*lo))*(1-2*lo/d)**2)
        return lo,hi,var,Z


def test(d,n,z):
    h=choose(d,n)
    X=I(d+1-n) if h==n else X_interval(d,h,F(1,n))
    g=Guard(d,n,X)
    trace=[]
    mode=g.certify(F(z),trace=trace)
    print(d,n,z,h,mode,dict(g.stats),'atoms',len(g.atoms),'duals',len(g.candidates),
          [(float(a),float(c)) for tag,a,c in trace if tag=='fail'],flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Disable -O for proof checks')
    for row in sys.argv[1:]:
        d,n,z=row.split(',')
        test(int(d),int(n),z)
