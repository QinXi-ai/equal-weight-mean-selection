"""Exact regressions for the cluster decomposition and coordinate factor."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product


def matrix_sum(weights, vectors):
    d = len(vectors[0])
    return [[sum(w*v[i]*v[j] for w, v in zip(weights, vectors, strict=True))
             for j in range(d)] for i in range(d)]


def centered(vectors, weights):
    mean = [sum(w*a for w, a in zip(weights, row, strict=True))
            for row in zip(*vectors, strict=True)]
    return [[a-b for a, b in zip(v, mean, strict=True)] for v in vectors], mean


def coordinate(n, b, x, y, stats):
    # y = E K / x. Rearrange the two moment bounds without radicals.
    assert 0 < x <= n and F(n, 2*n-1) <= b <= 1
    assert y - (2*y-1)*x <= b*(1-x/n)
    assert (y-1)**2*x <= b*(1-x/n)
    if y >= 1:
        if x*y <= 1:
            assert y - (2*y-1-b/n)*x >= ((y-1)**2+b/n)/y
        else:
            assert ((y-1)**2+b/n)*x >= ((y-1)**2+b/n)/y
        assert (y-1)**2 <= b*y-b/n
        if (y-1)**2 == b*y-b/n:
            assert x*y == 1
            stats['sharp coordinates'] += 1
    if x < F(1, 2):
        assert y <= (b-(1+b/n)*x)/(1-2*x)
    stats['coordinate checks'] += 1


def example(n, b, pi, points, laws, stats):
    # Within each group we draw uniformly, independently, with replacement.
    m, d = len(pi), len(points[0][0])
    x = [n*a for a in pi]
    assert sum(pi) == sum(w for w, _ in laws) == 1
    means, within = [], []
    for p in points:
        w = [F(1, len(p))]*len(p)
        z, mu = centered(p, w)
        means.append(mu)
        within.append(matrix_sum(w, z))
    z, mu = centered(means, pi)
    between = matrix_sum(pi, z)
    bias = [[F(v)-a for v, a in zip(k, x, strict=True)] for _, k in laws]
    group = matrix_sum([w for w, _ in laws], bias)
    count_means = [sum(w*k[i] for w, k in laws) for i in range(m)]
    for i in range(m):
        for j in range(m):
            # In all test laws the between-group bound is saturated.
            assert group[i][j] == b*x[i]*((i == j)-pi[j])
        coordinate(n, b, x[i], count_means[i]/x[i], stats)
    atoms, weights = [], []
    for w, k in laws:
        assert min(k) >= 0 and sum(k) == n
        slots = [points[i] for i in range(m) for _ in range(k[i])]
        prob = w
        for slot in slots:
            prob /= len(slot)
        for output in product(*slots):
            atoms.append([F(sum(row), n)-a
                          for row, a in zip(zip(*output, strict=True), mu, strict=True)])
            weights.append(prob)
    assert sum(weights) == 1
    observed = matrix_sum(weights, atoms)
    for i in range(d):
        for j in range(d):
            extra = sum(c*S[i][j] for c, S in zip(count_means, within, strict=True))/n**2
            assert observed[i][j] == (b/n)*between[i][j]+extra
            stats['matrix entries'] += 1
    stats['selection atoms'] += len(atoms)
    stats['instances'] += 1


def run():
    stats = Counter()
    for n in range(2, 13):
        b = F(n, 2*n-1)
        pi = [F(1, 2*n), 1-F(1, 2*n)]
        p = [[(1, 1), (1, -1)], [(0, 0)]]
        example(n, b, pi, p, [(F(1), (1, n-1))], stats)
        example(n, b, pi, p, [(F(1), (0, n))], stats)
    pairs = list(combinations(range(5), 2))
    laws = [(F(1, len(pairs)), tuple(int(i in S) for i in range(5))) for S in pairs]
    # Means and fluctuations have overlapping directions.
    points = [[tuple(int(i == j)+sign*(i+1)*(j+1) for j in range(5))
               for sign in (-1, 1)] for i in range(5)]
    example(2, F(3, 4), [F(1, 5)]*5, points, laws, stats)
    assert stats['sharp coordinates'] == 11
    print('PASS cluster conditional matrix laws', dict(stats))
    grid = Counter()
    for n in (2, 3, 5, 10):
        s = F(n, 2*n-1)
        for b in (s, (1+s)/2, F(1)):
            for j in range(1, 12*n+1):
                x = F(j, 12)
                k = j//12
                for a in range(13 if k < n else 1):
                    p = F(a, 12)
                    if (1-p)*(k-x)**2+p*(k+1-x)**2 <= b*x*(1-x/n):
                        coordinate(n, b, x, (k+p)/x, grid)
    print('PASS two-adjacent-count grids', dict(grid))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    run()
