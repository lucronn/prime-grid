"""Reciprocal mass of prime divisors reached by smooth exponents."""

from fractions import Fraction
from math import gcd, lcm, prod

from flint import arb, ctx, fmpz

from proth_binary_interval import LIMIT
from proth_cm58wraplogarchive import prime_index

STEPS = 16
LAST = 512 * STEPS
SMALL = 71


def order_classes():
    """For order d of 3, test (3/q) = (-1)^k on q = 1 + kd."""
    for d in range(1, 13):
        period = lcm(2*d, 12) // d
        reduced = [k for k in range(period) if gcd(1 + k*d, 12) == 1]
        valid = [k for k in reduced if ((1 + k*d) % 12 in (1, 11)) == (k % 2 == 0)]
        assert len(valid) * (1 if d == 6 else 2) == len(reduced)


def prime_bins():
    """Upper log-derivative weights with integer rounding within each bin."""
    divisors = prime_index(0, 7200, range(3, 85, 2)).tolist()
    assert divisors[-1]**2 > LIMIT
    primes = prime_index(0, LIMIT + 1, divisors)
    assert len(primes) + 1 == 3_019_815
    start = int(primes.searchsorted(SMALL, side="right"))
    small = [2] + primes[:start].tolist()
    assert prod(Fraction(p, p-1) for p in small) < 8

    bins = []
    scale = 1 << 52
    for j in range(1, LIMIT.bit_length()*STEPS + 1):
        end = int(fmpz(1 << j).root(STEPS))
        assert end**STEPS <= 1 << j < (end+1)**STEPS
        stop = int(primes.searchsorted(end, side="right"))
        if stop <= start:
            continue
        block = primes[start:stop]
        least = int(block[0])
        assert len(block) * (scale // (least - 1) + 1) < 2**63
        upper = int((scale // (block - 1) + 1).sum())
        bins.append((j, least, arb(j * upper) / scale))
        start = stop
    assert start == len(primes)
    return small, bins


def large_factors(bins):
    """Expand the majorant through LAST and also evaluate G(1), G'(1)/G(1)."""
    value, slope = arb(1), arb(0)
    for j, p, weight in bins:
        value *= (-p * weight/j * (-arb(1)/p).log1p()).exp()
        slope += weight * p/(p-1)

    coefficients = [arb(1)]
    history = [[arb(0)] * j for j, _, _ in bins]
    for i in range(1, LAST + 1):
        total = arb(0)
        for (j, p, weight), sums in zip(bins, history):
            if j > i:
                break
            # One running geometric sum for each residue modulo j.
            r = i % j
            sums[r] = coefficients[i-j] + sums[r]/p
            total += weight * sums[r]
        coefficients.append(total/i)
    return coefficients, value, slope


def order_distribution():
    small, bins = prime_bins()
    coefficients, value, slope = large_factors(bins)
    for p in reversed(small):
        first = ((p-1)**STEPS - 1).bit_length()
        step = (p**STEPS - 1).bit_length()
        mass = arb(p)/(p-1)**2
        value *= 1 + mass
        slope += mass * (first + arb(step)/(p-1)) / (1 + mass)
        sums = [arb(0)] * step
        prior = coefficients
        coefficients = prior.copy()
        for i in range(first, LAST + 1):
            r = i % step
            sums[r] = prior[i-first] + sums[r]/p
            coefficients[i] += sums[r]/(p-1)
        if p == 3:
            # Multiplying by exactly one factor of 2 costs zero bins and weight one.
            exceptional = [x-y for x, y in zip(coefficients, prior)]

    assert coefficients[0] == 2 and exceptional[0] == 0
    tail = value*slope - sum(i*x for i, x in enumerate(coefficients))
    assert 0 < tail < arb("1.41e-24")
    print("Total majorant mass, first moment beyond cutoff", value, tail)
    return coefficients, exceptional, tail


def interval_bound(z, k, fallback):
    """Integrate the Brun–Titchmarsh majorant above 1/16 of the cutoff."""
    if k > 0:
        return fallback.min(((k*z).log1p() + arb(1)/512) / k)
    return fallback


def reciprocal_bounds(distribution, bits, cost):
    coefficients, exceptional, tail = distribution
    log2 = arb(2).log()
    log12 = arb(12).log()
    general, three = arb(0), arb(0)
    for i, weight in enumerate(coefficients):
        t = arb(i)/STEPS
        x = arb(2)**t
        z = cost * x * (x + 2) / (bits << bits)
        fallback = z.min((24*z).log1p())
        depth = (bits - t - 7)*log2
        ordinary = interval_bound(z, depth/2, fallback)
        general += weight * ordinary
        if cost == 2:
            restricted = interval_bound(z, depth - log12, ordinary)
            three += exceptional[i]*ordinary + (weight - exceptional[i])*restricted

    tail_cost = tail * (log2/STEPS + (1 + 3*log2 + (arb(cost)/bits).log1p())/(LAST+1))
    # The original estimate sums 1/q. Cover 1/(q-1) as well.
    ratio = 1 + arb(1)/(1 << bits)
    return (general + tail_cost)*ratio, (three + tail_cost)*ratio if cost == 2 else None


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 192
    order_classes()
    distribution = order_distribution()
    print("Cutoff bits, base 3, general cost 2, general cost 2^78")
    for bits, bounds in [
        (160, ("0.308", "0.479", "6.74")),
        (192, ("0.0391", "0.0629", "1.517")),
        (224, ("0.00546", "0.00887", "0.312")),
        (256, ("0.000748", "0.001221", "0.0582")),
        (288, ("0.0000978", "0.000160", "0.00988")),
        (320, ("0.00001211", "0.0000198", "0.001538")),
        (384, ("1.58e-7", "2.59e-7", "2.97e-5")),
        (512, ("1.50e-11", "2.46e-11", "5.13e-9")),
    ]:
        generic, base_three = reciprocal_bounds(distribution, bits, 2)
        many, _ = reciprocal_bounds(distribution, bits, 1 << 78)
        results = (base_three, generic, many)
        assert all(0 < x < arb(upper) for x, upper in zip(results, bounds))
        print(bits, *(x.str(11) for x in results))
