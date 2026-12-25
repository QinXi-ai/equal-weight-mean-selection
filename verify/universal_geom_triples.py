"""Exact local tangent and curvature audit for section 14."""
from fractions import Fraction as F
from itertools import combinations


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def trans(a):
    return list(zip(*a))


def mul(a, b):
    return [[dot(x, y) for y in trans(b)] for x in a]


def det(a):
    return sum(a[0][j] * (a[1][(j + 1) % 3] * a[2][(j + 2) % 3] -
                         a[2][(j + 1) % 3] * a[1][(j + 2) % 3])
               for j in range(3))


def inv(a):
    d = det(a)
    return [[(a[(j + 1) % 3][(i + 1) % 3] * a[(j + 2) % 3][(i + 2) % 3] -
              a[(j + 1) % 3][(i + 2) % 3] * a[(j + 2) % 3][(i + 1) % 3]) / d
             for j in range(3)] for i in range(3)]


def gram(T, x, y):
    return x[0] * y[0] - x[1] * y[1] / T - x[2] * y[2]


def verify(T, points, water=False):
    x = [[1 - 2 * p, T - 2 * d, -2 * h] for p, d, h in points]
    g = [[gram(T, u, v) for v in x] for u in x]
    assert all(g[i][i] == 1 - T for i in range(3))
    if det(g) == 0:
        assert not water
        return "singular"
    a = [[-v / (T - 1) for v in row] for row in g]
    if water:
        assert all(a[i][j] > 1 for i, j in combinations(range(3), 2))
    assert det(a) < 0
    b = inv(g)
    if any(b[i][i] == 0 for i in range(3)):
        assert not water
        return "null"
    sign = [1 if b[i][i] > 0 else -1 for i in range(3)]
    c = [[sign[i] / b[i][j] if sign[i] == sign[j] else 0
          for j in range(3)] for i in range(3)]
    kind = "mixed"
    if sum(sign) in (-3, 3):
        kind = "time" if sign[0] < 0 else "space"
        r = det([[1 / v for v in row] for row in a])
        u, v, w = a[0][1], a[1][2], a[0][2]
        target = ((T - 1)**3 * det(a)**5 * u*u*v*v*w*w * r /
                  ((u*u - 1)*(v*v - 1)*(w*w - 1)*(u-v*w)**2 *
                   (v-u*w)**2*(w-u*v)**2))
        assert det(c) == -sign[0] * target
        if r >= 0:
            assert not water and kind == "time"
            return "unresolved"
    assert det(c) > 0 and c[0][0] > 0 and c[0][0]*c[1][1] > c[0][1]**2
    dual = mul(b, x)
    assert all(gram(T, u, v) == (i == j) for i, u in enumerate(x)
               for j, v in enumerate(dual))
    tangent = [[[((j == (i+1) % 3) - (j == (i+2) % 3))*v for v in dual[j]]
                for j in range(3)] for i in range(3)]
    for i, row in enumerate(tangent):
        assert all(gram(T, x[i], z) == 0 for z in row)
        for other in tangent:
            assert sum(c[j][k] * gram(T, row[j], other[k])
                       for j in range(3) for k in range(3)) == 0
    return kind


def main():
    water = 0
    for n in (12, 13, 37, 100):
        for b in (F(11, 20), F(2, 3), F(3, 4), F(9, 10)):
            beta = b / n
            u, eta, k = 1 - beta, 1 - b, 2*b-1-beta
            for s in (F(0), (u - eta) / 2, u - eta):
                tau = (eta+s) / (u+2*s)
                q = k / (n*b-1)
                a = 1 + 2*q*tau*tau/(1-2*tau)
                assert a*a+(3*q-1)*a+2*q-1 < 0
                pts = []
                for j in (1, 2, 4, 7, 8):
                    t = tau*j/8
                    h = t*(eta-u*t)/(1-2*t)
                    pts.append((t-h, b*t, h))
                for tri in combinations(pts, 3):
                    assert verify(n*b, tri, True) == "time"
                    water += 1
    kinds = {}
    T = F(10)
    pts = []
    for r in (F(4, 5), F(3, 4), F(2, 3)):
        for z in (F(-1, 4), F(-1, 6), F(-1, 8), F(0), F(1, 7), F(1, 5)):
            p = (1-r)/(1-r*r/T-z*z)
            pts.append((p, p*r, p*z))
    for tri in combinations(pts, 3):
        name = verify(T, tri)
        kinds[name] = kinds.get(name, 0) + 1
    print("water triples", water)
    print("other triples", kinds)
    print("PASS")


if __name__ == "__main__":
    main()
