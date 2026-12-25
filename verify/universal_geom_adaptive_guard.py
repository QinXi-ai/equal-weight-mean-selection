"""Use the adaptive inverse theorem and an optional lattice refinement."""
from fractions import Fraction as F

from universal_geom_adaptive import PARAMS, sqrt_floor
from universal_geom_center_guard import Guard as CenterGuard
from universal_geom_spread import I, X_interval, choose


class Guard(CenterGuard):
    def water_polys(self):
        rows = super().water_polys()
        a,h,c,p,d,v = PARAMS
        b,n,e = self.bb,self.n,self.e
        T = b*n
        if T*v>=1:
            coeff = a+h/(T*sqrt_floor(sqrt_floor(T)))
            scale = 4*b*(1+p/T)
            if T+p>=c:
                v0 = max(F(0),(4*b*b/(e+self.sigma)**2-coeff)/(T+p))
                c = p+(c-p)/(1+d*v0)
            rows.insert(1,((coeff+c)/scale,2*e*(coeff-c)/scale,
                           ((coeff+c)*e*e-4*b*b)/scale))
        return rows

    def additional(self,a,c,z,u,rhs,den):
        if (c-a)*32>self.n:
            return None
        n = self.n
        q = 1/self.lam
        r = 2-F(1,n)-q
        e = r*max(F(0),rhs/den)
        l,h = a+z,min(F(n),c+u)
        if l>h:
            return 'capacity'
        mid = min(h,max(l,F(n,2)))
        mass = mid*(1-mid/n)
        low = (q-F(1,n))*z+1-q
        cross = min(l*low,h*low)
        f = r*z+2*e
        # Trial h's are exact rationals chosen near the continuous minimizer.
        h0 = l*(low+(1-z)*f)/(q*(1-2*z)**2+4*(1-z)*z*f)
        if h0<=0:
            return None
        H = (a+c)/2
        X = (z+u)/2
        y = H+X+h0*(1-2*X)
        trials = (F(round(2*h0),2),h0,
                  (y//1+F(1,2)-H-X)/(1-2*X))
        for t in trials:
            if not 0<t<l/(2*u):
                continue
            yl = a+t+min((1-2*t)*z,(1-2*t)*u)
            yh = c+t+max((1-2*t)*z,(1-2*t)*u)
            sq = (min(yl-yl//1,1+yh//1-yh)**2 if yl//1==yh//1 else 0)
            left = 2*t*(1-u)*(l-2*t*u)
            if (2*t).denominator!=1:
                left -= u*sq/2
            right = mass-2*t*cross+q*t*t*(1-2*z)**2-sq
            if left>=0 and left*f>right:
                return 'lattice'
        return None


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
        for d,n,z in ((68,21,'0.29'),(100,27,'0.264'),(300,59,'0.181'),
                      (300,59,'0.182'),(512,86,'0.153')):
            test(d,n,F(z))
