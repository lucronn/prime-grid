"""Find a 13-prime line at a step of 30,030 and test the rule on fresh single numbers."""
from collections import Counter
from math import gcd, prod, sqrt
from random import Random
from time import process_time

from flint import ctx, fmpz

from grid_straight_check import LAST, PRIMES, prime, wheel

STEP = 30_030
LENGTH = 13
LIMIT = 719
MAX_START = LAST-(LENGTH-1)*STEP
SMALL = tuple(p for p in PRIMES if p <= LIMIT)


def visible_runs():
    # A divisor could equal the first term if it is small. All later
    # terms exceed LIMIT, so the ordinary divisibility test is safe there.
    small = []
    for n in SMALL:
        if all((n+i*STEP) % p for i in range(1, LENGTH) for p in SMALL):
            small.append(n)
    modulus, starts, filters = wheel(STEP, length=LENGTH, limit=LIMIT)
    counts = Counter()
    shortlist = small.copy()
    for offset in range(0, MAX_START+1, modulus):
        values = starts+offset
        values = values[(values > LIMIT) & (values <= MAX_START)]
        for good in filters:
            p = len(good)
            values = values[good[values % p]]
            if p in (31, 71, 151, 251, LIMIT):
                counts[p] += len(values)
        shortlist.extend(map(int, values))
    print("Wheel period, residues", modulus, len(starts))
    print("Starts above 719 by cutoff", sorted(counts.items()))
    assert len(shortlist) == len(set(shortlist)) == 284 and not small
    terms = 0
    hits = []
    for n in shortlist:
        for i in range(LENGTH):
            terms += 1
            if not prime(n+i*STEP):
                break
        else:
            hits.append(n)
    assert terms == 787 and hits == [14_933_623]
    first = hits[0]
    for i in range(-1, LENGTH+1):
        assert bool(fmpz(first+i*STEP).is_prime()) == (0 <= i < LENGTH)
    print("Possible starts, shortlist, trial checks, hits", MAX_START, len(shortlist), terms, hits)


def fresh_starts():
    # Fixed rule. Score only n, before asking whether any neighbor is prime.
    modulus, starts, filters = wheel(STEP, length=LENGTH, limit=LIMIT)
    starts = starts.astype('int64')
    assert modulus == 45_242_610 and 1600*modulus > LAST+2_129_922*32767
    rng = Random(30030)
    screen = prod(SMALL)
    controls = 8
    count = hits = control_hits = shared = 0
    differences = []
    for period in range(1600, 2112):
        low = period*modulus
        values = starts+low
        for good in filters:
            values = values[good[values % len(good)]]
        selected = set(map(int, values))
        assert len(selected) == len(values)
        # Rejection sampling gives a uniform draw from the screened
        # starts in this period. Each control draw is independent.
        sample = []
        while len(sample) < controls*len(selected):
            n = rng.randrange(low, low+modulus)
            if gcd(n, screen) == 1:
                sample.append(n)
        shared += len(selected.intersection(sample))
        count += len(selected)
        a = sum(fmpz(n).is_prime() for n in selected)
        b = sum(fmpz(n).is_prime() for n in sample)
        hits += a
        control_hits += b
        differences.append((a-b/controls, len(selected)))
    assert (count, hits, control_hits, shared) == (12_530, 5_877, 46_988, 0)
    # Compare within each period and allow variation across periods.
    delta = (hits-control_hits/controls)/count
    groups = len(differences)
    variance = sum((d-delta*n)**2 for d,n in differences)*groups/(groups-1)
    print("Fresh interval", 1600*modulus, 2112*modulus-1)
    print("Chosen, controls, shared values", (hits, count), (control_hits, count*controls), shared)
    print("Rates, difference, period-based reference SE",
          hits/count, control_hits/(count*controls), delta, sqrt(variance)/count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    visible_runs()
    print("Search CPU seconds", process_time()-started)
    fresh_starts()
    print("Total CPU seconds", process_time()-started)
