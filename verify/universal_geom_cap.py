"""Rational verification of the truncation tangent and occupancy bounds."""
from fractions import Fraction as F
from itertools import product


def check_tangent():
    cells = 0
    points = 0
    caps = 0
    for j in range(2, 16):
        w = F(j, 32)
        tau = 2*w*(1-w)
        val = lambda x:(tau-x)/(1-2*x)
        r = lambda x:x*val(x)
        for M in (w/2, w, (w+tau)/2, tau, (tau+F(1,2))/2, F(1,2), F(1), F(2)):
            for k in range(1, 6):
                t = min(w,M)*k/5
                if t == M:
                    continue
                g = val(t)
                gp = (2*tau-1)/(1-2*t)**2
                rp = g+t*gp
                den = r(t)+(M-t)*rp
                c = g+(M-t)*r(t)*gp/den
                a = -r(t)**2*gp/den
                assert den > 0 and a > 0
                assert a*(M-t)+c*r(t) == g*r(t)
                assert -a+c*rp == gp*r(t)+g*rp
                if M < tau:
                    expected = ((M-t)**2*(1-2*tau)*(tau-2*(1-tau)*t) /
                               ((1-2*M)*(1-2*t)**3*den))
                    assert c-val(M) == expected >= 0
                def gap(x):
                    return a*max(0,M-x)+c*r(x)-val(x)*r(x)
                right = min(M,tau)
                def poly(x):
                    return gap(x)*(1-2*x)**2
                slope = (poly(right)/(right-t)**2-poly(0)/t**2)/right
                for l in range(13):
                    x = tau*l/12
                    assert gap(x) >= 0
                    if x<=M:
                        assert poly(x) == (x-t)**2*(poly(0)/t**2+slope*x)
                    points += 1
                cells += 1
            if M > w:
                for k in range(9):
                    theta = w+(tau-w)*k/8
                    y = theta/w
                    expr = (tau-theta)*(M-w)/((1-2*theta)*w*w)
                    bound = max(0,2*M-theta)**2/(4*M*theta)
                    assert expr <= (2-y)*(M*y/theta-1) <= bound
                    caps += 1
    return cells, points, caps


def occupancy():
    samples = 0
    for b, n, lo, hi in product((F(2,3),F(3,4),F(9,10)), (12,50),
                                (F(1,8),F(1,4),F(1,3)), (F(1,2),F(3,4))):
        k = 2*b-1-b/n
        M = lo
        c = b-k*(M+hi)/2
        q = M*(b-k*M/2)
        a = F(3,2)-hi
        assert c > 0 and 0<q<1
        for j in range(9):
            x = M+(hi-M)*j/8
            assert b*x-k*x*x/2 >= c*(x-M)+q
        for m in (1,2,3,5,7,11,23,55,100):
            for j in range(1,31):
                E = F(j,10)
                upper = 1-q
                if E>=q:
                    upper = max(upper,F(1,2)-q+q/(4*E)+(1/(4*q)-a)*E)
                assert upper <= 1-q+max(0,1/(4*q)-a)*E
                rhs = upper + q*m + a*E - F(1,2)
                assert rhs>=0 and rhs*rhs >= (m-1)*E+F(1,4)
                samples += 1
    return samples


if __name__ == "__main__":
    print("tangent cells, tangent points, correction terms", *check_tangent())
    print("occupancy envelope samples",occupancy())
    print("PASS")
