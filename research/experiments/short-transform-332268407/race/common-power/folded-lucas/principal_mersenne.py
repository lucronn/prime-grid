"""Pool a Mersenne exponent interval and locate up to two hits from a short residue."""

from itertools import combinations, combinations_with_replacement
from math import gcd, lcm, prod
from random import Random
from statistics import median
from time import process_time

from flint import fmpz

FIRST = 335_544_235
STOP = 500_000_000
# For unit exponents, each local factor product determines both residues, unordered.
TAGS = [(4, 5), (5, 31), (7, 127), (9, 73), (11, 2047),
        (13, 8191), (58, 65077), (73, 2298041)]
FIELD = 754_974_721
ORDER = 188_743_680
MODULUS = lcm(4, FIELD, *(q for _, q in TAGS))


def tables():
    assert fmpz(FIELD).is_prime() and pow(2, ORDER, FIELD) == 1
    assert all(pow(2, ORDER//int(p), FIELD) != 1 for p, _ in fmpz(ORDER).factor())
    assert ORDER > STOP-FIRST
    assert lcm(*(r for r, _ in TAGS)) > 2*(STOP-FIRST)
    result = {}
    for r, q in TAGS:
        assert pow(2, r, q) == 1 and q > 1
        units = [i for i in range(r) if gcd(i, r) == 1]
        words = {i: (pow(2, i, q)-1) % q for i in units}
        singles = {v: i for i, v in words.items()}
        pairs = {words[i]*words[j] % q: (i, j)
                 for i, j in combinations_with_replacement(units, 2)}
        assert len(singles) == len(units)
        assert 2*len(pairs) == len(units)*(len(units)+1)
        result[r] = singles, pairs
    return result


def word(exponents):
    return prod(pow(2, p, MODULUS)-1 for p in exponents) % MODULUS


def decode(g, tags, first=FIRST, last=STOP):
    """Use parity, local pairs and a final field check. Outside the promise, verify any guess."""
    if g % 2 == 0 or last-first >= ORDER or first > last:
        raise ValueError("Invalid word or interval")
    pair = g % 4 == 1
    period, starts = 1, {0}
    sum_residue = 0
    for r, q in TAGS:
        item = tags[r][pair].get(g % q)
        if item is None:
            return ()
        local = item if pair else (item,)
        # The orders are coprime except for a shared factor two between 4 and 58.
        common = gcd(period, r)
        reduced = r//common
        inverse = pow(period//common, -1, reduced)

        def lift(x, a):
            return x+period*((a-x)//common*inverse % reduced)

        if (sum(local)-sum_residue) % common:
            return ()
        sum_residue = lift(sum_residue, sum(local))
        starts = {lift(x, a) for x in starts for a in local if not (a-x) % common}
        period *= reduced

    assert period > 2*(last-first)
    if pair:
        total = 2*first+(sum_residue-2*first) % period
    for start in sorted(starts):
        p = first+(start-first) % period
        if p > last:
            continue
        choice = (p,)
        if pair:
            if not p < total-p <= last:
                continue
            choice = p, total-p
        if word(choice) == g and all(fmpz(i).is_prime() for i in choice):
            return choice
    return ()


def pooled(exponents):
    """Return the product of the primes, with no knowledge of the hit indices."""
    a, t = exponents[0], exponents[-1]
    assert 3 <= a <= t <= 2*a-2
    modulus = prod((fmpz(1) << p)-1 for p in exponents)
    state = fmpz(4)
    for _ in range(a-1):
        state = (state*state-2) % modulus
    lower = modulus.gcd(state-2)
    for _ in range(t-a+1):
        state = (state*state-2) % modulus
    upper = modulus.gcd(state-2)
    assert upper % lower == 0
    return upper//lower, lower


def individual(exponents):
    hits = []
    for p in exponents:
        modulus = (fmpz(1) << p)-1
        state = fmpz(4)
        for _ in range(p-2):
            state = (state*state-2) % modulus
        if state == 0:
            hits.append(p)
    return hits


def controls():
    tags = tables()
    print("Readout modulus, bits, period", MODULUS, MODULUS.bit_length(),
          lcm(*(r for r, _ in TAGS)))
    print("Local pair counts", [len(y) for _, y in tags.values()])
    rng = Random(41003)
    batches = rows = hits = partial = 0
    for a in range(5, 151):
        window = [p for p in range(a, 2*a-1) if fmpz(p).is_prime()]
        for exponents in (window, [p for p in window if rng.randrange(2)]):
            if not exponents:
                continue
            expected = [p for p in exponents if fmpz((fmpz(1) << p)-1).is_prime()]
            assert expected == individual(exponents)
            g, lower = pooled(exponents)
            assert g == prod((fmpz(1) << p)-1 for p in expected)
            assert int(g % MODULUS) == word(expected)
            batches += 1
            partial += lower > 1
            hits += len(expected)
            rows += len(exponents)
    print("Batches, rows, prime occurrences, nonunit lower", batches, rows, hits, partial)
    # Including composite exponents supplies repeated small factors in the modulus.
    g, lower = pooled([15, 17, 19, 21, 23, 25, 27])
    assert lower % 49 == 0 and g == ((1 << 17)-1)*((1 << 19)-1)
    print("Early factors removed", lower)

    # Every exponent here is coprime to the tag periods.
    chosen = [p for p in range(101, 201) if fmpz(p).is_prime()]
    g, _ = pooled(chosen)
    assert decode(int(g % MODULUS), tags, 101, 200) == (107, 127)
    print("Actual two-hit readout", int(g % MODULUS), decode(int(g % MODULUS), tags, 101, 200))

    # The layout is tested on artificial hits at real exponent sizes.
    sample = [p for start in (FIRST, (FIRST+STOP)//2, STOP-1500)
              for p in range(start, start+1500) if fmpz(p).is_prime()]
    sample = sorted(set(sample[:14]+sample[len(sample)//2-8:len(sample)//2+8]+sample[-14:]))
    count = 0
    start = process_time()
    for size in range(3):
        for positions in combinations(sample, size):
            assert decode(word(positions), tags) == positions
            count += 1
    print("Injected subsets, CPU ms", count, round(1000*(process_time()-start), 3))

    for a in (32, 64, 128, 256):
        exponents = [p for p in range(a, 2*a-1) if fmpz(p).is_prime()]
        pooled_times, direct_times = [], []
        for _ in range(3):
            start = process_time()
            g, _ = pooled(exponents)
            middle = process_time()
            expected = individual(exponents)
            stop = process_time()
            assert g == prod((fmpz(1) << p)-1 for p in expected)
            pooled_times.append(middle-start)
            direct_times.append(stop-middle)
        print("Pool start, count, pooled and direct ms", a, len(exponents),
              round(1000*median(pooled_times), 4), round(1000*median(direct_times), 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the arithmetic checks")
    controls()
