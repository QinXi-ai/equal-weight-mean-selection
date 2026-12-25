"""Exact arithmetic audit of the two-block endpoint construction in section 12."""
from fractions import Fraction as F
from itertools import product


def phi(t):
    x = t - (t // 1)
    return x * (1 - x)


def law(r, s, t, w, z):
    d = s - t + w - z
    assert s + t == w + z == r and d in (-1, 0, 1)
    if d < 0:
        return {(j, i, l, k): a for (i, j, k, l), a in law(r, t, s, z, w).items()}
    if d == 1:
        if w == r:
            return {(k, l, i, j): a for (i, j, k, l), a in law(r, w, z, s, t).items()}
        assert (s, t, w, z) == (r, 0, F(1, 2), r - F(1, 2))
        return {(1, 0, 1, 1): z, (1, 0, 0, 0): F(1, 2), (0, 0, 1, 0): 1 - r}
    assert (w, z) == (t, s)
    q = s * t * (2 * r - 1) / r
    return {
        (1, 1, 1, 1): q,
        (1, 1, 0, 0): s * t / r,
        (0, 0, 1, 1): s * t / r,
        (1, 0, 0, 1): s * s / r - q,
        (0, 1, 1, 0): t * t / r - q,
        (0, 0, 0, 0): 1 - r + q,
    }


def check(r, means, atoms):
    assert sum(atoms.values()) == 1 and min(atoms.values()) >= 0
    val = sum((-1) ** i * p for i, p in enumerate(means))
    for point in atoms:
        assert sum((-1) ** i * x for i, x in enumerate(point)) == val
    for i, p in enumerate(means):
        for j, q in enumerate(means):
            m = sum(x * a[i] * a[j] for a, x in atoms.items())
            if i == j:
                target = p
            else:
                c = 1 if i // 2 == j // 2 else (1 - r) / r
                target = p * q * (1 - (-1) ** (i + j) * c)
            assert m == target, (r, means, i, j, m, target)


def verify_expansion(r, means, atoms):
    pieces = [(F(1, 7), F(2, 7), F(4, 7)), (F(1, 3), F(2, 3)),
              (F(2, 5), F(3, 5)), (F(1, 4), F(1, 4), F(1, 2))]
    assert max(x * y for x, ys in zip(means, pieces) for y in ys) <= F(1, 2)
    expanded = {}
    for a, prob in atoms.items():
        labels = [range(len(ws)) if u else (-1,) for ws, u in zip(pieces, a)]
        for choices in product(*labels):
            b = []
            w = prob
            for i, (ws, j) in enumerate(zip(pieces, choices)):
                if j >= 0:
                    w *= ws[j]
                b.extend(int((l == j) != bool(i % 2)) for l in range(len(ws)))
            expanded[tuple(b)] = w
    idx = [i for i, ws in enumerate(pieces) for _ in ws]
    c = [x * y for x, ys in zip(means, pieces) for y in ys]
    p = [1 - x if i % 2 else x for i, x in zip(idx, c)]
    assert all(sum(a) == sum(p) for a in expanded)
    for i in range(len(c)):
        for j in range(len(c)):
            m = sum(w * a[i] * a[j] for a, w in expanded.items())
            t = 1 if idx[i] // 2 == idx[j] // 2 else (1 - r) / r
            assert m == (p[i] if i == j else p[i] * p[j] - t * c[i] * c[j])
    return len(expanded)


def main():
    n = 80
    cases, expanded = {-1: 0, 0: 0, 1: 0}, 0
    for a in range(n + 1, 2 * n + 1):
        r = F(a, 2 * n)
        for i in range(a + 1):
            for d in (-1, 0, 1):
                j = n * d + a - i
                if j < 0 or j > a:
                    continue
                s, w = F(i, 2 * n), F(j, 2 * n)
                t, z = r - s, r - w
                if phi(s - t) > r * (1 - r):
                    continue
                assert phi(w - z) <= r * (1 - r)
                means = s, t, w, z
                atoms = law(r, *means)
                check(r, means, atoms)
                cases[d] += 1
                if a % 10 == 0 and i % 10 == 0 and max(means) <= F(3, 4):
                    expanded += verify_expansion(r, means, atoms)
    print("endpoint tests by signed total", cases, "total", sum(cases.values()))
    print("expanded labeled atoms", expanded)
    print("PASS")


if __name__ == "__main__":
    main()
