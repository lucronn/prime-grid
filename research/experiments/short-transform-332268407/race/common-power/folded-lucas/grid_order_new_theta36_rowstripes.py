"""Independent row-grid starts with a common slope and a pooled survivor budget."""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import comb, gcd, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from grid_affine_depth import mertens
from grid_order_new_theta36_rowjump import (
    DOMAIN, N, ROWS, TWO, WIDTH, prove, row_lookup, sparse_hits,
)
from grid_order_new_theta36_rowmask import START_BITS, wheel
from grid_strip_holdout import small_primes


STRIPES = (4, 8, 16, 32, 64, 256)
HALF = arb("0.5")


@dataclass(frozen=True)
class YieldBound:
    before_trim: arb
    mean: arb
    variance: arb
    one_stripe: arb
    covariance: arb

    def success(self, cap):
        """Lower bound for the probability of finding and proving a prime."""
        gap = self.mean - cap
        assert cap > 0 and gap >= 0
        second = self.variance + gap**2
        single = self.one_stripe*gap + self.covariance + (second.sqrt() - gap)/2
        return self.before_trim - single/cap - second/cap**2 - TWO**-41

    def sufficient_cap(self):
        """First cap certified by this formula in the increasing range."""
        assert self.one_stripe > arb("0.34")
        low = 1
        high = int((self.mean - self.variance.sqrt()).floor().unique_fmpz())
        if self.success(high) < HALF:
            return None
        while high - low > 1:
            middle = (high + low)//2
            if self.success(middle) > HALF:
                high = middle
            else:
                low = middle
        assert self.success(high) > HALF and self.success(low) < HALF
        return high


def bounds(stripes, domain=DOMAIN, width=WIDTH):
    """Common V, independent starts and with-replacement row indices in each stripe."""
    assert stripes in STRIPES and ROWS % stripes == 0
    assert DOMAIN//stripes <= domain <= DOMAIN
    assert 9_700 <= width <= 9_900
    count = ROWS//stripes
    density = 1/(N*TWO.log())
    mu = width*density
    upper = mu*(1 + TWO**-52)
    h = mu*(1 - TWO**-26) - 12*mu**2
    f_second = ((upper + 24*mu**2)/domain
                + mu**2*(1 + TWO**-23)*(1 + arb(18)/width**2))
    f_var = f_second - h**2

    def hit(draws, variance):
        # The largest quadratic remainder for the miss probability is at zero.
        ideal = 1 - (1-h)**draws
        curvature = (ideal - draws*h*(1-h)**(draws-1))/h**2
        return ideal - curvature*variance

    raw = hit(ROWS, f_var/stripes)
    stripe_low = hit(count, f_var)
    stripe_high = 1 - (1-upper)**count
    assert 0 < stripe_low < stripe_high and stripes*stripe_high < 1
    one = stripes*stripe_high*(1-stripe_high)**(stripes-1)
    coefficient = ((1-stripes*stripe_high)*(1-stripe_high)**(stripes-2)
                   + 2*stripes*(stripe_high - stripe_low))

    lower_y, upper_y = mertens(50)
    row_high = width/lower_y
    mean = ROWS*row_high + TWO**-700
    variance = (mean*(1 + arb(count-1)/domain)
                + 18*stripes*(count/lower_y)**2 + TWO**-700)
    g_var = row_high/domain + 18/lower_y**2 + TWO**-700

    # At the smaller cutoff, disclose the full residue of the start.
    # The primorial has log2 below 2*2^25 by the central binomial bound.
    small_high = width/wheel(25*TWO.log())[0]
    bt = arb("4.32")
    rounding = 1 + TWO**(2**26 - START_BITS)
    assert 2*N*(1 + TWO**-492)*rounding/(START_BITS - 2**26 - 1) < bt
    row_excess = upper*(small_high - width/upper_y) + bt*mu*(1 + small_high.sqrt()/2)
    covariance = ROWS*(coefficient*row_excess
                       + g_var.sqrt()*(f_second.sqrt() + count*f_var.sqrt()))
    return YieldBound(raw, mean, variance, one, covariance)


def tables():
    for stripes in STRIPES:
        full = bounds(stripes)
        cap = full.sufficient_cap()
        short = bounds(stripes, DOMAIN//stripes)
        short_cap = short.sufficient_cap()
        assert short_cap <= 2_590_000
        candidates = []
        for width in range(9_760, 9_811):
            candidate = bounds(stripes, width=width).sufficient_cap()
            if candidate is not None:
                candidates.append((candidate, width))
        print("Starts, raw lower, variance upper, covariance upper, full cap, full lower,"
              " short cap, short lower at 2590000, best tested (cap, width)",
              stripes, full.before_trim.str(12), full.variance.str(12),
              full.covariance.str(12), cap, full.success(cap).str(15),
              short_cap, short.success(2_590_000).str(12), min(candidates))


def exact_control():
    """Check the conditional covariance and trimming argument over all small grids."""
    q, d, domain, width = 11, 17, 3, 4
    stripes, slots, cap = 3, 2, 6
    total = 0
    success = Fraction()
    for v in range(1, 6):
        states = Counter()
        for z in range(d):
            rows = [[1 + q*(d+z+t*v+i) for i in range(width)] for t in range(domain)]
            for drawn in product(range(domain), repeat=slots):
                labels = [label for t in drawn for label in rows[t]]
                prime = sum(int(fmpz(n).is_prime()) for n in labels)
                survivors = sum(gcd(n, 30) == 1 for n in labels)
                states[prime, survivors] += 1
        size = sum(states.values())
        probability = Fraction(sum(c for (p, s), c in states.items() if p), size)
        mean = Fraction(sum(c*s for (p, s), c in states.items()), size)
        cov = Fraction(sum(c*s for (p, s), c in states.items() if p), size) - probability*mean
        weighted = Fraction()
        one = 0
        for group in product(states, repeat=stripes):
            copies = prod(states[item] for item in group)
            prime = sum(p for p, s in group)
            survivors = sum(s for p, s in group)
            singleton = sum(p > 0 for p, s in group) == 1
            if singleton:
                weighted += copies*(survivors - stripes*mean)
                one += copies
            take = min(cap, survivors)
            miss = Fraction(comb(survivors-prime, take), comb(survivors, take))
            x = Fraction(max(0, survivors-cap), cap)
            assert not prime or miss <= singleton*x + x*x
            success += copies*(1-miss)
            total += copies
        coefficient = (1-stripes*probability)*(1-probability)**(stripes-2)
        assert weighted / size**stripes == stripes*coefficient*cov
        assert Fraction(one, size**stripes) == stripes*probability*(1-probability)**(stripes-1)
    assert total == 5*(d*domain**slots)**stripes
    print("Exact grids with multiplicity, probability after trimming", total, success/total)


def screened(q, d, v, starts, indices, domain, width, primes):
    """Share the modular slope and intercept calculation among the starts."""
    lookups = [row_lookup(rows) for rows in indices]
    live = [[bytearray([1])*width for t in rows] for rows in indices]
    for p in primes:
        base = (-pow(q, -1, p) - d) % p
        slope = -v % p
        for z, lookup, flags in zip(starts, lookups, live, strict=True):
            offset = (base-z) % p
            for row, first in sparse_hits(p, slope, offset, domain, width, lookup):
                flags[row][first::p] = bytes(1 + (width-1-first)//p)
    return live


def reduced():
    """Run every stripe count and both domain policies with 181-bit labels."""
    rng = Random(7_250_693)
    q, target = (1 << 61)-1, 1 << 180
    d = (target+q-1)//q
    assert fmpz(q).is_prime() and 3*target < q**3
    primes = list(small_primes(3001))
    wheel_product = prod(primes)
    total_rows, width = 512, 12
    positions = duplicates = survivors = primes_seen = trimmed = tests = proofs = 0
    for stripes in STRIPES:
        for domain, cap in ((1024, 430), (1024//stripes, 7)):
            v = rng.randint(1, d >> 48)
            starts = [rng.randrange(d) for _ in range(stripes)]
            indices = [[rng.randrange(domain) for _ in range(total_rows//stripes)]
                       for _ in starts]
            live = screened(q, d, v, starts, indices, domain, width, primes)
            pool = []
            for z, rows, masks in zip(starts, indices, live, strict=True):
                duplicates += len(rows) - len(set(rows))
                for t, flags in zip(rows, masks, strict=True):
                    for i, flag in enumerate(flags):
                        n = 1 + q*(d + z + t*v + i)
                        assert target < n < 3*target
                        assert flag == (gcd(n, wheel_product) == 1)
                        positions += 1
                        if flag:
                            pool.append(n)
                            primes_seen += int(fmpz(n).is_prime())
            survivors += len(pool)
            trimmed += len(pool) > cap
            for n in rng.sample(pool, min(cap, len(pool))):
                tests += 1
                prime = bool(fmpz(n).is_prime())
                passed = pow(2, (n-1)//2, n) == (-1 if n % 8 in (3, 5) else 1) % n
                assert passed or not prime
                if passed:
                    base = rng.randrange(1, n)
                    proved = prove(n, [q], 0, base)
                    assert proved == (prime and pow(base, (n-1)//q, n) != 1)
                    proofs += proved
                    break
    print("Positions, repeated rows, survivors, primes, trimmed, Euler tests, proofs",
          positions, duplicates, survivors, primes_seen, trimmed, tests, proofs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    start_time = process_time()
    tables()
    exact_control()
    reduced()
    print("CPU seconds", round(process_time() - start_time, 3))
