"""Test a telescoping prime bitmap across odd exponents of 1+5*2^m."""
from hashlib import sha256
from math import expm1, isqrt, log, prod
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz


FIRST = 332_192_807
CUTOFF = 1 << 16
FINAL_CUTOFF = 1 << 18
SEGMENT = 1 << 21


def bitmap(low_product, a):
    """Recover the indicators at bit positions m-a from G modulo 2^(3a-1)."""
    mask = (1 << (2*a-1))-1
    z = ((low_product-1) >> a)*pow(5, -1, mask+1) & mask
    lower = z & ((1 << a)-1)
    diagonal = sum(1 << (2*j) for j in range(a) if (lower >> j) & 1)
    pairs = (lower**2-diagonal)//2
    return (z - (5 << a)*pairs) & mask


def endpoints(a, exponents):
    """Compute just the two residues on the same squaring chain."""
    t = exponents[-1]
    p = prod((fmpz(5) << m)+1 for m in exponents)
    x = pow(fmpz(3), 5 << (a-1), p)
    y = pow(x, 1 << (t-a+1), p)
    denominator = p.gcd(x-1)
    numerator = p.gcd(y-1)
    assert numerator % denominator == 0
    return int(numerator//denominator), denominator


def direct(exponents):
    return [m for m in exponents if pow(fmpz(3), 5 << (m-1), (fmpz(5) << m)+1)
            == (fmpz(5) << m)]


def scaled():
    labels = prime_count = cancellations = 0
    for a in range(3, 80, 2):
        for t in (2*a-1, 3*a-2):
            exponents = range(a, t+1, 2)
            primes = [m for m in exponents if fmpz(1+(5 << m)).is_prime()]
            assert primes == direct(exponents)
            g, denominator = endpoints(a, exponents)
            assert g == prod(1+(5 << m) for m in primes)
            assert bitmap(g % (1 << (3*a-1)), a) == sum(1 << (m-a) for m in primes)
            labels += len(exponents)
            prime_count += len(primes)
            cancellations += denominator != 1
    print("78 batches, labels, prime occurrences, cancellations", labels,
          prime_count, cancellations)
    # Stress the quadratic correction with arbitrary dense subsets.
    for a in (3, 5, 7, 9, 11, 13):
        for selector in range(1 << a):
            bits = [2*j for j in range(a) if (selector >> j) & 1]
            g = prod(1+(5 << (a+j)) for j in bits)
            assert bitmap(g % (1 << (3*a-1)), a) == sum(1 << j for j in bits)
    print("all subsets at A=3,5,7,9,11,13 verified")
    for a in (31, 63, 127, 191):
        exponents = range(a, 3*a-1, 2)
        start = process_time()
        g, _ = endpoints(a, exponents)
        recovered = bitmap(g % (1 << (3*a-1)), a)
        shared_ms = (process_time()-start)*1000
        start = process_time()
        primes = direct(exponents)
        direct_ms = (process_time()-start)*1000
        assert recovered == sum(1 << (m-a) for m in primes)
        print("A, shared ms, direct ms", a, round(shared_ms, 4), round(direct_ms, 4))


def isolate(labels, parity, rng):
    """Four random parity tests, then bisect a subset of known odd occupancy."""
    for _ in range(4):
        selected = [label for label in labels if rng.getrandbits(1)]
        if parity(selected):
            while len(selected) > 1:
                cut = len(selected)//2
                if parity(selected[:cut]):
                    selected = selected[:cut]
                else:
                    selected = selected[cut:]
            return selected[0]
    return None


def check_isolation():
    rng = Random(724)
    verified = skipped = max_queries = 0
    for a in range(5, 64, 2):
        exponents = list(range(a, 2*a, 2))
        primes = set(direct(exponents))
        for _ in range(8):
            queries = 0

            def parity(selected):
                nonlocal queries
                queries += 1
                if not selected:
                    return False
                g, _ = endpoints(a, selected)
                odd = g % 3 == 2
                assert odd == (len(primes.intersection(selected)) % 2 == 1)
                return odd

            result = isolate(exponents, parity, rng)
            assert queries <= 4 + (len(exponents)-1).bit_length()
            max_queries = max(max_queries, queries)
            if result is not None:
                assert result in primes
                verified += 1
            elif primes:
                skipped += 1
    print("isolation successes, misses on nonempty sets, max probes", verified, skipped,
          max_queries)


def prime_table(limit):
    flags = bytearray([1])*(limit+1)
    flags[:2] = bytes(2)
    for p in range(2, isqrt(limit)+1):
        if flags[p]:
            flags[p*p::p] = bytes((limit-p*p)//p+1)
    return [i for i, flag in enumerate(flags) if flag]


def progression(a, q):
    """First index and exact period of 5*2^a*4^j = -1 mod q."""
    if q in (2, 3, 5) or pow(-10, (q-1)//2, q) != 1:
        return None
    target = -pow(5*pow(2, a, q), -1, q) % q
    # Find both a discrete log and the first positive return to 1.
    width = isqrt((q-1)//2)+1
    babies = {}
    x = 1
    for j in range(width):
        if x == 1 and j:
            return (babies[target], j) if target in babies else None
        babies[x] = j
        x = x*4 % q
    inverse = pow(x, -1, q)
    current = 1
    first = None
    for i in range(width+1):
        if first is None and target*current % q in babies:
            first = i*width + babies[target*current % q]
        if i and current in babies:
            period = i*width + babies[current]
            return (first, period) if first is not None else None
        current = current*inverse % q
    raise AssertionError("Missing order of 4")


def check_progressions(primes):
    for q in primes:
        if q > 1024:
            break
        found = progression(FIRST, q)
        actual = [j for j in range(q) if (1+5*pow(2, FIRST+2*j, q)) % q == 0]
        assert actual == (list(range(found[0], q, found[1])) if found else [])


def sieve():
    primes = prime_table(FINAL_CUTOFF)
    check_progressions(primes)
    start = process_time()
    steps = []
    deeper = []
    for q in primes:
        hit = progression(FIRST, q)
        if hit:
            first, period = hit
            assert 0 <= first < period and pow(4, period, q) == 1
            assert (1+5*pow(2, FIRST+2*first, q)) % q == 0
            target = steps if q <= CUTOFF else deeper
            target.append(hit)
    print("trial primes, active progressions in two stages", len(primes), len(steps), len(deeper))
    density = prod(1-1/q for q in primes)
    middle = (FIRST+1)//2
    first_counts = []
    counts = []
    hashes = []
    total_width = 0
    for lo, hi in [(0, middle), (middle, FIRST)]:
        digest = sha256()
        count = first_count = 0
        mean = 0.0
        for offset in range(lo, hi, SEGMENT):
            length = min(SEGMENT, hi-offset)
            live = np.ones(length, dtype=np.bool_)
            for first, period in steps:
                live[(first-offset) % period::period] = False
            first_count += np.count_nonzero(live)
            for first, period in deeper:
                live[(first-offset) % period::period] = False
            digest.update(np.packbits(live, bitorder="little").tobytes())
            indices = np.flatnonzero(live)
            count += len(indices)
            shifts = FIRST + 2*(offset+indices)
            total_width += int(shifts.sum()) + 3*len(indices)
            mean += float(np.sum(1/(shifts*log(2) + log(5))))/density
        if lo == 0:
            queries = 4 + (count-1).bit_length()
            print("first interval parity limit, modeled recovery", queries,
                  round(-expm1(-mean)*15/16, 6))
        first_counts.append(first_count)
        counts.append(count)
        hashes.append(digest.hexdigest())
        print("range, tested, after 16 and 18 bits, modeled mean, bitmap hash",
              (FIRST+2*lo, FIRST+2*(hi-1)), hi-lo, first_count, count, round(mean, 6),
              digest.hexdigest())
    assert first_counts == [17_046_501, 17_046_371]
    # Independent order-factorization scan, with 8,000,000 positions per segment.
    assert counts == [15_167_584, 15_168_224]
    assert hashes == [
        "cb919856fa09f8770c392a1043a8ead2ee0e451c22cd3e7a99e63fd56a2ec38e",
        "b3812dba394f61f550ff250a4e0946f30c4ff73dcd6874b60a716a0670cad68e",
    ]
    print("CPU seconds for the sieve and summary", round(process_time()-start, 3))
    print("total composites, remaining", FIRST-sum(counts), sum(counts))
    # Each modulus has log2 size strictly between m+2 and m+3.
    print("total modulus bit bounds", total_width-sum(counts), total_width)
    print("low product bytes and decoded packed bytes", (3*FIRST+6)//8, (FIRST+7)//8)
    with ctx.workprec(128):
        for m in [FIRST, 3*FIRST-2]:
            lower = arb(5).log()+m*arb(2).log()
            digits = (lower/arb(10).log()).floor().unique_fmpz()
            assert digits == ((lower+arb(2)**-64)/arb(10).log()).floor().unique_fmpz()
            print("M, decimal digits", m, int(digits)+1)


if __name__ == "__main__":
    scaled()
    check_isolation()
    sieve()
