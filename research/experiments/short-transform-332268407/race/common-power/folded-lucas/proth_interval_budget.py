"""Conditional shared-residue probabilities after grid and adaptive trial division."""

from fractions import Fraction
from math import ceil

from flint import arb, ctx

from proth_binary_interval import COUNT, LIMIT
from proth_cm58wraplogarchive import prime_index
from proth_interval_archive import LAST, survivors
from proth_interval_density import split_bound

ARCHIVE = 1_790_584
FREE = 1 << 85
EXTRA = 1 << 78
YEAR = 365 * 86400
TEST = 2_256_001
AVAILABLE = YEAR - 1000 - 564_000
SLOTS = AVAILABLE // TEST


def initial_product():
    """Enclose M(N) by flooring 1/p and rounding 1/(p-1) upwards."""
    stop = 10_034
    primes = prime_index(0, stop, range(3, 101, 2)).tolist()
    split_bound(primes[1:])  # Verify the class number bound for the fallback.
    head = arb(2)
    for p in primes:
        head *= arb(p) / (p - 1)
    count = len(primes) + 1
    lower = upper = 0
    scale = 1 << 50
    block = 1 << 22
    assert (block // 2) * (scale // stop + 1) < 2**63
    for start in range(stop, LIMIT + 1, block):
        q = prime_index(start, min(start + block, LIMIT + 1), primes)
        count += len(q)
        lower += int((scale // q).sum())
        upper += int((scale // (q - 1) + 1).sum())
    assert count == 3_019_815
    lo, hi = head * (arb(lower) / scale).exp(), head * (arb(upper) / scale).exp()
    assert arb("31.5859") < lo < hi < arb("31.5863")
    print("M(N) bounds", lo, hi)
    return lo, hi


def mertens(x, sign):
    logx = arb(x).log()
    return arb.const_euler().exp() * logx * (1 + sign * arb("0.2") / logx**2)


def eta(x):
    """GRH log-error for the remaining quadratic product, with |D| <= 8N."""
    logx = arb(x).log()
    c = (arb(1)/6 + arb("5.8") / logx) * arb(8 * LIMIT).log()
    c += arb("10.6") + arb("26.6") / logx
    return 2 * (c + (logx + 2)/8) / arb(x).sqrt() + arb(4)/(x - 2)


def fallback():
    """Bound H(X)/H(T) at every T >= X using the class number bound."""
    n = arb(LIMIT)
    assert (4*n).sqrt() * (2 + (2*n).log()) < 300_000
    initial = sum(Fraction(1, (1 << j)*k*k) for j in range(8) for k in range(1, 64, 2))
    assert initial > Fraction(244, 100) and (1 << 7)*63**2 < LIMIT // 25
    assert 20 * (600_000/n).sqrt() + 256*25/n < arb("2.44")
    lower = (1 + (25*FREE/n).log()) * (5*arb.pi()/101) / mertens(FREE, 1)
    return mertens(FREE, 1) / (4 * lower) * (arb(4)/(FREE - 2)).exp()


def error(mean):
    return 4 * mean**2 * mean.exp() / (LAST - 1)


def verify_requirement(p, minimum):
    """Check the probability ceiling one trial below the stated requirement."""
    h = minimum - 1
    upper = 1 - (1 - p)**h + error(h*p)
    assert upper < arb("0.5")
    print("Required tests, T4-years, upper probability one test earlier",
          minimum, arb(minimum*TEST)/YEAR, upper)


def main():
    mask = survivors()
    count = int(mask.sum())
    assert mask.size == COUNT and count == 7_398_429
    assert LAST == 536_838_145 and 4 * COUNT < LAST and SLOTS == 13
    print("Excluded, remaining, count ratio", COUNT - count, count, arb(COUNT)/count)
    lo, hi = initial_product()
    rate = arb("1.20e-7")

    def base(x, queries):
        log_error = arb(1)/(LIMIT - 2) + arb(2*queries)/(x - 3)
        return rate * mertens(x, 1) / lo * log_error.exp()

    low = rate * mertens(LAST, -1) / hi * (-eta(LAST)).exp()
    high = base(LAST, ARCHIVE) * eta(LAST).exp()
    margin = error(count * high)
    lower = 1 - (1 - low)**count - margin
    upper = 1 - (1 - high)**count + margin
    assert arb("0.6334") < lower < upper < arb("0.6379")
    assert 100*SLOTS*high < arb("0.00017846")
    print("Grid and archive per survivor", low, high)
    print("Whole mask success interval, one-year ceiling", lower, upper, SLOTS*high)
    verify_requirement(high, 5_049_322)

    free = base(FREE, EXTRA)
    cap = arb("4.05e-7")
    assert free * eta(FREE).exp() < cap
    unconditional = SLOTS * free * fallback()
    assert 100*unconditional < arb("0.20528")
    print("Adaptive per survivor, one-year ceilings with and without GRH",
          free * eta(FREE).exp(), SLOTS*cap, unconditional)
    union = ceil(Fraction(10**9, 2*405))
    assert union == 1_234_568 and union*TEST > 88_317*YEAR
    required = 1_711_475
    verify_requirement(cap, required)
    assert required*TEST > 122_434*YEAR
    assert arb(AVAILABLE)/required < arb("18.097")
    assert arb(EXTRA)/(260*10**12*YEAR) > arb("36.86")
    print("Union-bound tests, time per test at shared-model threshold",
          union, arb(AVAILABLE)/required)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 144
    main()
