"""Exact finite part of the all-budget two-mass argument. Python 3.10+."""

from collections import defaultdict
from fractions import Fraction as F
from math import isqrt


def check(condition, *context):
    if not condition:
        raise ArithmeticError(context)


def branches(d, n):
    """Represent count-scale lower bounds as (a - sqrt(r)) / c."""
    yield n, 0, 2 * n - 1
    for p in range(2, min(n, d // 2) + 1):
        A, B = d - p, d - 2 * p + 1
        yield (p * (2 * A * n - B), p * B * (4 * A * n * (n - p) + p * B),
               2 * d * (p - 1) * n)


def at_least(roots, num, den):
    """Sign check before squaring. All denominators are positive."""
    for a, r, c in roots:
        left = den * a - num * c
        if left >= 0 and left * left >= den * den * r:
            return True
    return False


def rational_floor(roots, scale):
    # ceil(scale sqrt(r)) = isqrt(scale**2 r - 1) + 1 for r > 0.
    def lower(a, r, c):
        upper_radical = 1 + isqrt(scale * scale * r - 1) if r else 0
        return (scale * a - upper_radical) // c
    result = max(lower(*root) for root in roots)
    check(at_least(roots, result, scale) and not at_least(roots, result + 1, scale))
    return F(result, scale)


def repair(n, k, ell, roots):
    """Show that counts 2 and 3 in the second group cover the entire exception."""
    check(ell == 2, n, k, ell)
    j = n - 2
    f = F(j * (k - j), k - 1)
    delta = f - F((j - 1) * (k - j + 1), k - 1)
    b = rational_floor(roots, 1000)
    lo, hi = n - f / b, 1 / b
    check(0 < lo < hi < n and delta > 0 and 1 <= j < k, n, k, lo, hi)

    def prob(B):
        return (f - b * (n - B)) / delta

    def slack(B):
        return b * B * (1 - B / n) - (2 - B) ** 2 - (5 - 2 * B) * prob(B)

    for B in (lo, hi):
        check(0 <= prob(B) <= b * B <= 1, n, k, B)
        check(f - delta * prob(B) == b * (n - B), n, k, B)
    a, c = slack(lo), slack(hi)
    middle = 2 * slack((lo + hi) / 2) - (a + c) / 2
    check(min(a, middle, c) >= 0, n, k, a, middle, c)
    return b, (a, middle, c)


def main():
    # Fixed lower witness gamma_{200,15} and legality in the large-d proof.
    check(at_least([(16 * 184, 16 * 184 * 169, 200 * 15)], 74, 100))
    check(F(200, 57) > F(342, 100) and F(142, 100) ** 2 > 2)
    check(F(71, 100) ** 2 > F(1, 2) and F(71, 100) + F(1, 58) < F(74, 100))
    exceptional = defaultdict(list)
    tested = 0
    for d in range(3, 200):
        for n in range(3, (d + 4) // 2 + 1):
            roots = list(branches(d, n))
            for ell in range(2, n):
                k, j = d + 1 - ell, n - ell
                check(k >= 2 and 0 < j < k, n, k, ell)
                # Compare beta*n to M_ell + f_k(n-ell).
                num = (ell * ell // 4) * (k - 1) + j * (k - j) * (ell - 1)
                den = n * (ell - 1) * (k - 1)
                tested += 1
                if not at_least(roots, num, den):
                    repair(n, k, ell, roots)
                    exceptional[n].append(k)
    count = sum(map(len, exceptional.values()))
    print(f"Ordered endpoint tests: {tested}. Direct: {tested - count}. Repaired: {count}.")
    for n, sizes in sorted(exceptional.items()):
        print(f"n={n}, ell=2, k={sizes}")
    print("PASS: finite endpoint inequalities and entire exceptional intervals.")


if __name__ == "__main__":
    main()
