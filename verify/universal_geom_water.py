"""Integer-only checks for the water-level reduction in section 13."""
from fractions import Fraction as F
from math import isqrt


def branch_floor(d, n, p):
    delta = d - 2 * p + 1
    a = p * (2 * n * (d - p) - delta)
    b = p * delta * (4 * n * (d - p) * (n - p) + p * delta)
    s = 10**7
    return F(s * a - isqrt(s * s * b) - 1, 2 * n * d * (p - 1) * s)


def main():
    count = [0, 0]
    tight = None
    assert F(19, 6)**2 > 10
    assert F(9191, 12960)**2 > F(1, 2)
    for d in range(13, 120):
        for n in range(12, d):
            b, p = max((branch_floor(d, n, p), p)
                       for p in range(2, min(n, d // 2) + 1))
            assert F(n, 2 * n - 1) < b < 1
            a = (n - 1) * b / (n - b)
            if 2 * a * a >= 1:
                count[0] += 1
                continue
            score = 4 * a * a * n * (2 * d - n) / (d * d)
            assert score >= 1, (d, n, p, b, a, score)
            row = score, d, n, p
            tight = row if tight is None else min(tight, row)
            count[1] += 1
    print("by small theta", count[0], "by ratio", count[1], "total", sum(count))
    print("least certified ratio and (d,n,p)", *tight)
    print("PASS")


if __name__ == "__main__":
    main()
