"""Replay the late progression sample and the fixed-quota screening tariff."""

from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from math import comb, isqrt
from random import Random
from struct import Struct

from flint import fmpz

from gfn_family_column_price import (
    BATCH_SECONDS, EARLY, MARGIN, PLANS, SCREEN_SECONDS, WINDOWS, YEAR, screening,
)
from gfn_family_ordinal_price import CONTROLS
from structure import primes_through


def sample(menu):
    rng = Random(20261223972 if menu else 20261223971)
    start = EARLY << 22
    span = (1 << 61)-start if menu else (WINDOWS - EARLY) << 22
    bits = span.bit_length()
    counts = [0, 0, 0]
    digest = sha256()
    record = Struct("<QB")
    two = fmpz(2)
    for _ in range(1 << 20):
        offset = rng.getrandbits(bits)
        while offset >= span:
            offset = rng.getrandbits(bits)
        k = start + offset
        q = fmpz((k << 22) + 1)
        if q.is_prime():
            # Euler's criterion gives +1 for two at primes congruent to 1 mod 8.
            assert q % 8 == 1
            status = int(not menu or k < 5*2**58)
        else:
            status = 2 if pow(two, (q - 1) // 2, q) == 1 else 0
        counts[status] += 1
        digest.update(record.pack(k, status))
    assert sum(counts) == 1 << 20
    print("Other, prime within prefix, composite pass", *counts)
    print("SHA256 of little-endian k and status", digest.hexdigest())
    expected = ("411f86f02775046d2b78cab1995ce45535395883ba128610a90b0e8bd3d7d9b6" if menu else
                "f79d75ebd7efb343a6a913572739045a3f6aca3fc83e1da272e16668e5355066")
    assert digest.hexdigest() == expected
    return counts[1], counts[2]


def exponent(mean, observed):
    if observed == 0:
        return D(mean)
    if mean == 0:
        return D("Infinity")
    return D(mean - observed) + observed * (D(observed) / mean).ln()


def bounds(primes, composites):
    # Each search starts on opposite sides of the likelihood threshold.
    assert primes > 0
    lo, hi = 0, primes
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if exponent(mid, primes) >= 27:
            lo = mid
        else:
            hi = mid
    assert exponent(lo, primes) >= 27 > exponent(hi, primes)
    floor = lo
    lo, hi = composites, 2 * composites + 27
    while exponent(hi, composites) < 27:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if exponent(mid, composites) >= 27:
            hi = mid
        else:
            lo = mid
    assert exponent(hi, composites) >= 27 > exponent(lo, composites)
    print("Prime mean floor, composite pass mean ceiling", floor, hi)
    return floor, hi


def tariff():
    plan = PLANS[D(1)]
    baseline = D(CONTROLS[D(1)])
    assert (plan.jobs, plan.grants, plan.rank) == (1_582_313, 3_152_037, 3_418_894)
    assert plan.score == D(".500089126765061") and baseline == D("93490.705158")
    assert (WINDOWS, EARLY, YEAR) == (442_688_211_600, 1 << 26, 31_557_600)
    late = WINDOWS - EARLY
    batches = -(-late // 64)
    assert SCREEN_SECONDS == D("0.070374079") and MARGIN == D("1.25")
    assert BATCH_SECONDS == D("0.353919623")
    kernel = late * SCREEN_SECONDS * MARGIN * MARGIN
    setup = batches * BATCH_SECONDS
    assert screening() == (kernel + setup + 3 * 86_400) / YEAR
    print("Late windows, batches, kernel seconds, setup seconds", late, batches, kernel, setup)
    print("Late kernel T4-years", round(kernel / YEAR, 12))
    retained = baseline * YEAR - kernel
    for label, separate, mask in (("first", "48.7535", "21.939"),
                                  ("repeat", "42.0285", "20.3045"),
                                  ("ideal", "6", "1")):
        total = (retained + kernel * D(mask) / D(separate)) / YEAR
        saved = baseline - total
        print(label, "T4-years, saved, percent saved, overall speedup",
              *(round(x, 12) for x in (total, saved, 100 * saved / baseline, baseline / total)))


def reflection_price(menu, prime, composite):
    # Pair types are indexed by the number of columns in the pair.
    width = (1 << 39 if menu else WINDOWS) - EARLY
    positions = D(width << 22)
    lower = positions*prime/2**20
    upper = positions*composite/2**20
    fee = width*D(".1099594984375")/YEAR
    sizes = [comb(2675, j)*comb(2675, 2-j) for j in range(3)]
    assert sum(sizes) == comb(5350, 2)
    for power in (2, 6):
        def cost(bits):
            return (power*bits << 21)//70

        natural = sum(n*cost(b) for n, b in zip(sizes, [70, 160, 90], strict=True))
        reciprocal = sum(n*cost(b) for n, b in zip(sizes, [140, 90, 180], strict=True))
        budget = 0
        for i, j in combinations_with_replacement(range(3), 2):
            multiplicity = sizes[i]*sizes[j] if i != j else comb(sizes[i], 2)
            budget += multiplicity*cost((2-i)*70+j*90)
        # Find a conservative 10^-10 grid point above the quadratic root.
        unit = 10**10
        discriminant = int((54**2 + 8*D(budget)/lower)*unit**2)
        root = 27+D(isqrt(discriminant)+1)/(2*unit)
        assert root*(root-54)*lower >= 2*budget
        gains = [natural, natural+reciprocal, natural+root*lower]
        prices = [(n+5350*upper)*fee/(5350*(lower+upper)) for n in gains]
        print("Uniform menu, order, counts, savings", menu, power, natural, reciprocal, budget,
              *(round(y, 7) for y in prices))


def small_orbits():
    # Include substantial exact multiplicities and genuine modular accidents.
    base = [2, 3, 5, 7, 11, 13, 17]
    entries = [Fraction(1, a*b) for a, b in combinations(base, 2)]
    entries += [Fraction(23*a*b) for a, b in combinations(base, 2)]
    rational = [x*y for x, y in combinations(entries, 2)]
    multiplicities = Counter(rational).values()
    multiplicity = max(multiplicities)
    background = sum(comb(t, 2) for t in multiplicities)
    counts = Counter()
    for n in (2, 4, 8, 16, 32):
        for order in (2, 6):
            exponent = n*order
            used = Counter()
            for q in primes_through(2048):
                if q < 257 or (q-1) % (2*n):
                    continue
                labels = [pow(x.numerator*pow(x.denominator, -1, q), exponent, q)
                          for x in entries]
                values = set(labels)
                by_pivot = Counter(x*y % q for x, y in combinations(values, 2))
                # Enumerate each orbit by its smaller representative.
                inverses = [(x, pow(x, -1, q)) for x in values]
                for pivot in range(1, q):
                    orbits = {min(x, pivot*y % q) for x, y in inverses}
                    assert len(values)-len(orbits) == by_pivot[pivot]
                counts["pivots"] += q-1
                counts["gates"] += 1
                hidden = len(entries)-len(values)
                direct = sum(comb(t, 2) for t in Counter(labels).values())
                assert hidden <= direct
                used["direct"] += direct
                residues = [x*y % q for x, y in combinations(labels, 2)]
                assert by_pivot[1] <= residues.count(1)
                used["fixed"] += residues.count(1)
                # Subtract the constant background from equal rational products.
                pairs = sum(comb(t, 2) for t in Counter(residues).values())
                different = pairs-background
                used["pairs"] += different
                best = max(by_pivot.values(), default=0)
                assert best*(best-multiplicity) <= 2*different
                counts["failed bound with multiplicity one"] += best*(best-1) > 2*different
            # Smallest q > 2^8, column denominators < 2^8, row numerators < 2^13.
            assert used["direct"] <= len(rational)*(exponent*21//8)
            assert used["fixed"] <= len(rational)*(exponent*26//8)
            assert used["pairs"] <= comb(len(rational), 2)*(exponent*42//8)
    print("Reduced orbit check", multiplicity, counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable replay assertions")
    with localcontext() as context:
        context.prec = 60
        tariff()
        for menu in (False, True):
            reflection_price(menu, *bounds(*sample(menu)))
        small_orbits()

