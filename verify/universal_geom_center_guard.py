"""Apply the centered inverse criterion to the water and dispersion bounds."""
from fractions import Fraction as F
from math import lcm

from finite_bridge_geometry import positive, product, square4
from universal_geom_centered import PARAMS
from universal_geom_spread import Guard as SpreadGuard, choose, X_interval, I


class Guard(SpreadGuard):
    def water_polys(self):
        rows = super().water_polys()
        a,h,c,p,v = PARAMS
        b,n,e = self.bb,self.n,self.e
        T = b*n
        if T*v>=1:
            coeff = a+h/T
            scale = 4*b*(1+p/T)
            rows.append(((coeff+c)/scale,2*e*(coeff-c)/scale,
                         ((coeff+c)*e*e-4*b*b)/scale))
        return rows

    def test(self,t0,t1,N,A,C):
        if super().test(t0,t1,N,A,C):
            return True
        if len(self.terms)<2 or self.terms[1][2]>0:
            return False
        n = self.n
        h,j,k = self.terms[1]
        g = tuple((1-self.bb/n)*(self.theta-t) for t in (t0,t1))
        v = (1-2*t0,1-2*t1)
        den = (A-C*t0,A-C*t1)
        D = product(den,v)
        S = tuple(N*x for x in product((t0,t1),g))
        G = product(g,g)
        H = product((t0,t1),den)
        coef = [F(0)]*5
        for i in range(3):
            for q in range(3):
                coef[i+q] -= (n*N*G[i]*H[q]+h*S[i]*S[q]+j*S[i]*D[q]+k*D[i]*D[q])
        scale = lcm(*(x.denominator for x in coef))
        self.stats['center-quartics'] += 1
        return positive(tuple(int(x*scale) for x in coef))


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
        for d,n,z in ((68,21,'0.297'),(100,27,'0.265'),(100,28,'0.264'),
                      (300,59,'0.181'),(512,86,'0.153'),(512,86,'0.154')):
            test(d,n,F(z))
