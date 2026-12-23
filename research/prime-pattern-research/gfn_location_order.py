"""Conditional two- and three-location certificates for the ideal GFN prior."""

from itertools import product
from math import comb, prod

from flint import arb, arb_mat, ctx

from gfn_blind_score import endpoint
from gfn_size_conditioning import HEIGHTS, nominal
from gfn_thin_test import kernel, poisson


PAIR = {4: (1, 3, 4), 7: (1, 2, 3, 4, 5, 7), 8: (1, 2, 4, 6, 8),
        9: (2, 3, 9), 10: (3, 4, 10)}
TRIPLE = {7: (0, 1, 2, 4), 8: (0, 1, 2, 3, 4, 5), 16: (1, 2, 5, 6),
          18: (1, 2, 5, 6), 25: (2, 3, *range(5, 26))}
SCORE = (10000000, -5668209, -3910069, 5384223, 12324468, 7020469, 671012,
         -7984113, -13002131, -11264677, 680902, 26435984, 69601947,
         133780170, 222572031, 339578908)


def falling(x, d):
    return prod(x-i for i in range(d))


def witness(mean, visible, purity, frequency, support, order):
    """Fit column sums and homogeneous factorial equations on a proposed support."""
    hidden = mean-visible
    p = visible/mean
    cutoff = max(support)
    entries = [(x, j) for x, js in support.items() for j in js]

    def original(x, j):
        return poisson(visible, j)*poisson(hidden, x-j)

    target = [sum(original(x, j) for x in range(j, cutoff+1)) for j in range(cutoff+1)]
    target[0] -= purity
    if order == 2:
        # Signed third difference on each x > cutoff, preserving its first two moments.
        removed = (-visible).exp()-sum(original(x, 0) for x in range(cutoff+1))
        for j, delta in enumerate((-1, 3, -3, 1)):
            target[j] -= delta*removed
        assert target[0].contains(0)
        first = cutoff+1
        assert comb(first, 2)*(visible/hidden)**2 > 3
        tail_ratio = max(1+3*hidden/(first*visible), 1+(hidden/visible)**3/comb(first, 3))
        assert tail_ratio*frequency < arb(".001")
        for d in range(3):
            assert sum(delta*falling(j, d) for j, delta in enumerate((-1, 3, -3, 1))) == 0

    columns = range(int(order == 2), cutoff+1)
    matrix = [[int(j == y) for _, j in entries] for y in columns]
    rhs = [[target[y]] for y in columns]
    for row in support:
        for d in range(1, order+1):
            matrix.append([falling(j, d)-falling(x, d)*p**d if x == row else 0
                           for x, j in entries])
            rhs.append([0])
    assert len(matrix) == len(entries)
    solution = arb_mat(matrix).solve(arb_mat(rhs))
    weights = {key: solution[i, 0] for i, key in enumerate(entries)}
    assert all(w > 0 for w in weights.values())
    assert purity*frequency < original(0, 0)
    ratios = [frequency*w/original(x, j) for (x, j), w in weights.items()]
    assert all(r < arb(".102") for r in ratios)
    for y in range(cutoff+1):
        actual = sum((w for (_, j), w in weights.items() if j == y), arb(0))
        assert (actual-target[y]).contains(0)
    for x, js in support.items():
        mass = sum(weights[x, j] for j in js)
        # Conditional probability for every ordered success/failure pattern.
        for ones in range(order+1):
            probability = sum(weights[x, j]*falling(j, ones)*falling(x-j, order-ones)
                              for j in js)/(mass*falling(x, order))
            assert (probability-p**ones*(1-p)**(order-ones)).contains(0)
    print("Order, purity, min cell, max conditional tag rate on finite support",
          order, purity.str(12), min(weights.values()).str(10), max(ratios).str(10))


def certificate(mean, frequency):
    """Interpolate a minorant per row and integrate it directly by the binomial pmf."""
    mu = arb(4).log()
    p = mu/mean
    f = [arb(v)/10**7 for v in SCORE]+[arb(1372)]*19
    assert min(f) > -2
    bound = arb("1e-6")
    excess = []
    expectations = []
    start = 1
    for stop, nodes in ((15, (0, 1, 2, 3)), (18, (1, 2, 5, 6)), (24, (2, 3, 6, 7)),
                        (25, (3, 5, 7, 8)), (34, (3, 5, 8, 9))):
        coefficients = arb_mat([[j**d for d in range(4)] for j in nodes]).solve(
            arb_mat([[f[j]] for j in nodes]))
        values = [sum(coefficients[d, 0]*j**d for d in range(4)) for j in range(stop+1)]
        excess.extend(v-f[j] for j, v in enumerate(values))
        for x in range(start, stop+1):
            expectations.append(sum(v*a for v, a in zip(values, kernel(x, p))))
        start = stop+1
    assert all(e < bound for e in excess)
    assert all(e > -bound for e in expectations)
    assert frequency > arb("3.1e-6")
    tail = poisson(mean, 35)/(1-mean/36)/arb("3.1e-6")
    expected = 1372+sum((f[j]-1372)*poisson(mu, j) for j in range(16))
    maximum = expected+2*bound+2*tail
    assert maximum < arb(".074")
    gap = (arb(".074")-maximum)/(1372-min(f))
    print("At 176, expected, conditional tail, y0 cap, tagged marginal TV floor",
          *(v.str(15) for v in (expected, tail, maximum, gap)))


if __name__ == "__main__":
    ctx.prec = 320
    mean = (arb(65536)/44).log()
    primes = [nominal(h, 44)*d for h, d in product(HEIGHTS, (arb(1), arb(".99")))]
    fixed = arb(".074")
    witness(mean, -fixed.log(), fixed, max(primes)/fixed, PAIR, 2)
    for prime in primes:
        u = 44/endpoint(prime)
        witness(mean, -u.log(), u, prime/u, PAIR, 2)
    witness(mean, (arb(175)/44).log(), fixed, max(primes)/fixed, TRIPLE, 3)
    certificate(mean, min(primes)/fixed)
