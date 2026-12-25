"""Feed the dispersion bound back into the smallest target and error moment."""
from fractions import Fraction as F
from universal_geom_guard import sqrt_up, down
from universal_geom_adaptive_guard import Guard as AdaptiveGuard, choose, X_interval, I
from universal_geom_adaptive import PARAMS, sqrt_floor


class Guard(AdaptiveGuard):
    def dispersion_info(self,a,c,z,u):
        info = self.water_bounds(a,c,u)
        if not info:
            return info
        A,B,C,P,d0,v = PARAMS
        b = self.bb
        T = self.n*b
        if T*v<1:
            return info
        h = A+B/(T*sqrt_floor(sqrt_floor(T)))
        scale = 4*b*(1+P/T)
        m = F(0)
        for _ in range(3):
            lo,hi,var,ehi = info
            gap = max(F(0),z-hi/self.d)
            if var<gap*gap:
                return ()
            y = max(lo,z)/self.d-sqrt_up(var-gap*gap)
            y = F((y*4096)//1,4096)
            if y<=m:
                break
            m = y
            e = self.g(m)
            if e<=0:
                return ()
            c0 = C
            if T+P>=C:
                v0 = max(F(0),(4*b*b/(e+self.sigma)**2-h)/(T+P))
                c0 = P+(C-P)/(1+d0*v0)
            extra = (((h+c0)/scale,2*e*(h-c0)/scale,
                      ((h+c0)*e*e-4*b*b)/scale),)
            info = self.water_bounds(a,c,u,extra)
            if not info:
                return info
        return info

    def improve_moments(self,l,u,var,ehi,total,v2):
        d,n = self.d,self.n
        diff = 2*u*(1-u)/(1-2*u)**2
        square = min(u*u*ehi/(1-2*u),ehi*ehi/d+diff*diff*var)
        ratio = F(n-1,d-n+1)
        for _ in range(3):
            v2 = square-total*total/d
            if v2<0:
                break
            t = down((l*l/d-ratio*(var+2*sqrt_up(var*v2)))/(1-2*l/d))
            if t<=total:
                break
            total = t
        return total,square-total*total/d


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
        for d,n,z in ((300,59,'0.181'),(512,86,'0.152'),(100,27,'0.26'),
                      (68,21,'0.285'),(512,85,'0.153')):
            test(d,n,F(z))
