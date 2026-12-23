"""Quadratic local factors of the common interval and their model sensitivity."""

from fractions import Fraction
from math import comb, isqrt

import numpy as np
from flint import arb

from proth_binary_interval import COUNT, LIMIT, offset


def wheel():
    """Upper bound the finite Mertens product using directed rounding."""
    flags = np.ones((LIMIT + 1) // 2, dtype=bool)
    flags[0] = False
    for p in range(3, isqrt(LIMIT) + 1, 2):
        if flags[p // 2]:
            flags[p*p // 2::p] = False
    assert flags.sum() + 1 == 3_019_815
    head = arb(2)
    for i in np.flatnonzero(flags[:500]):
        head *= arb(int(2*i + 1)) / int(2*i)
    # log(p/(p-1)) <= 1/(p-1). Even LIMIT * scale fits in signed int64.
    scale = 1 << 35
    tail = 0
    block = 1 << 20
    for start in range(500, len(flags), block):
        den = 2 * (start + np.flatnonzero(flags[start:start+block]))
        tail += int(np.sum(scale // den + 1))
    bound = head * (arb(tail) / scale).exp()
    assert bound < arb("31.590")
    print("Mertens product upper bound", bound)
    cutoff = isqrt(2 * LIMIT) // 2 + 1
    return [2*int(i) + 1 for i in np.flatnonzero(flags[:cutoff]) if i >= 2]


def split_bound(primes):
    """Cover all possible squarefree kernels a = 6j+5 by blocks in sqrt(2a)."""
    limit = isqrt(2 * LIMIT) + 1
    assert limit == 10_034
    x = 2
    covered = 0
    worst = Fraction()
    witness = None
    while x < limit:
        y = min(limit, x + max(1, x // 12))
        lo = (x*x + 1) // 12
        hi = min(COUNT, (y*y + 1) // 12)
        assert lo == covered
        if hi > lo:
            # Count each split prime once using a periodic indicator along j.
            # Extra cells allow a final partial period without dropping a label.
            counts = np.zeros(hi - lo + x, dtype=np.uint16)
            for p in primes:
                if p > x:
                    break
                roots = np.arange(1, (p + 1) // 2, dtype=np.int64)
                pattern = np.zeros(p, dtype=np.uint16)
                pattern[(-(roots**2 + 10) * pow(12, -1, p) - lo) % p] = 1
                periods = counts[:len(counts) // p * p].reshape(-1, p)
                periods += pattern
            index = int(counts[:hi-lo].argmin())
            minimum = int(counts[index])
            a = offset(lo + index)
            assert x*x <= 2*a < y*y
            assert minimum == sum(pow(-2*a, (p - 1)//2, p) == 1 for p in primes if p <= x)
            ratio = Fraction(y, 1 + minimum)
            if ratio > worst:
                worst, witness = ratio, (x, y, minimum, a)
        covered = hi
        x = y
    assert covered == COUNT and worst == Fraction(101, 5)
    assert witness == (94, 101, 4, 4655)
    print("Offsets covered, worst U/(1+s) bound, block and witness", covered, worst, witness)


def correction_bounds():
    n = arb(LIMIT)
    error = 4 / (n - 2)
    upper = 8 * arb(101) / (5 * arb.pi()) * error.exp()
    assert (8*n).sqrt() * (1 + (8*n).log()) < 417651
    delta = 2 * (2 * arb(417651) / n).sqrt()
    initial = sum(Fraction(1, (1 << j)*k*k) for j in range(8) for k in range(1, 64, 2))
    assert initial > Fraction(244, 100)
    assert (1 << 7)*63**2 < LIMIT // 25
    assert 9 * delta + 256*25/n < arb("2.44")
    lower = (1 + arb(25).log()) / 32 * (-error).exp()
    assert lower > arb("0.13183") and upper < arb("51.44") and upper/lower < 391
    print("Full product lower, upper, maximum ratio", lower, upper, upper/lower)

    log_n = n.log()
    constant = (arb(1)/6 + arb("5.8")/log_n) * (8*n).log() + arb("10.6") + arb("26.6")/log_n
    eta = 2 * (constant + (log_n + 2)/8) / n.sqrt() + error
    assert eta < arb("0.006865")
    assert (-eta).exp() > arb("0.99315") and eta.exp() < arb("1.00690")
    assert (2*eta).exp() < arb("1.01383")
    print("Under GRH, log bound and maximum ratio", eta, (2*eta).exp())


def coverage(low, high):
    """Exact seven-term moment lower bound under the specified thinning model."""
    rate = Fraction(12, 10**8)
    result = Fraction()
    for j in range(1, 8):
        pairs = comb(j, 2)
        term = (-1)**(j-1) * (j-pairs) * comb(COUNT, j) * rate**j
        if term > 0:
            result += term * low**j * (1 - Fraction(8*pairs, LIMIT-1))
        else:
            result += term * high**j
    return result


if __name__ == "__main__":
    split_bound(wheel())
    correction_bounds()
    equal = coverage(1, 1)
    varied = coverage(Fraction(99315, 100000), Fraction(100690, 100000))
    assert equal > Fraction(5525737, 10**7)
    assert varied > Fraction(5341664, 10**7)
    print("Conditional one or two, equal and varied rates", float(equal), float(varied))
