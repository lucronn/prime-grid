"""Short power, high word of a gcd, and exact interval counts."""

from collections import Counter
from itertools import product
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import ctx, fmpz, nmod_poly

from proth_diffusion_fareyintervalproduct import FIRST, LAST, SIZE, M, MOD, decode
from proth_diffusion_fareykernelpairs import decode_two


Q = 67_108_879
RADIX = 4*Q
WIDTH = 115


def tag(index):
    return 1+5*sum(pow(index, j, Q)*RADIX**(j-1) for j in range(1, 5))


def recover_tags(word):
    """Assumes at most four contributors. The constant field gives their count."""
    word, count = divmod(word, 5)
    sums = [0]
    for _ in range(count):
        word, value = divmod(word, RADIX)
        sums.append(value % Q)
    # Newton identities for a monic polynomial with the indices as roots.
    coeffs = [1]
    for j in range(1, count+1):
        total = sum(coeffs[j-i]*sums[i] for i in range(1, j+1))
        coeffs.append(-total*pow(j, -1, Q) % Q)
    roots = nmod_poly(coeffs[::-1], Q).roots()
    assert len(roots) == count
    return sorted(int(root) for root, _ in roots)


def high_tag(d, m):
    h = d >> m
    if not h:
        return 0
    s = isqrt(h//29)
    if 29*s*s != h or s < FIRST or s > LAST or (s-FIRST) % 6:
        return 0
    return tag((s-FIRST)//6)


def histogram(a, depth):
    k = 1 << depth
    return Counter(gcd(a, pow(x, k, a)+1) for x in range(a))


def local_choices(p, e, depth):
    """Counts for every valuation of the local gcd, by simple roots."""
    k = 1 << depth
    if (p-1) % (2*k):
        return [(1, p**e)]
    choices = [(1, (p-k)*p**(e-1))]
    for j in range(1, e):
        choices.append((p**j, k*(p-1)*p**(e-1-j)))
    choices.append((p**e, k))
    return choices


def predicted(factors, depth):
    pieces = [local_choices(p, e, depth) for p, e in factors.items()]
    return {prod(d for d, count in row): prod(count for d, count in row)
            for row in product(*pieces)}


def projection(factors, depth, weight):
    """The count divided by K, modulo K. Requires w(1)=0."""
    assert weight(1) == 0
    k = 1 << depth
    a = prod(p**e for p, e in factors.items())
    return sum(weight(p**e)*(a//p**e)
               for p, e in factors.items() if (p-1) % (2*k) == 0) % k


def controls():
    tests = points = literal = 0
    for a in [*range(3, 220, 2), 17**2*41, 257*97, 17*97*113, 233*929]:
        factors = {int(p): e for p, e in fmpz(a).factor()}
        for depth in (1, 2, 3, 4):
            k = 1 << depth
            counted = histogram(a, depth)
            assert predicted(factors, depth) == counted
            m = max(2, a.bit_length()//2)
            if a < 220:
                # Count y directly, including nonunits and zero x.
                direct = [sum((y*(pow(x, k, a)+1)) % a == 0
                              for y in range(1, (a >> m)+1)) for x in range(a)]
                assert Counter(direct) == Counter(d >> m for d in counted.elements())
                literal += 1
            for power in (1, 2):
                def weight(d):
                    return (d >> m)**power
                total = sum(weight(d)*count for d, count in counted.items())
                assert total % k == 0
                assert (total//k) % k == projection(factors, depth, weight)
            tests += 1
            points += a
    print("Histograms, direct x terms, literal y counts", tests, points, literal)


def factored_intervals():
    """Full local profiles of reduced pools, with no supplied prime labels."""
    groups = []
    for m in range(35, 52, 2):
        for first in range(0, 64, 8):
            groups.append((m, list(range(first, first+8)), 31))
    groups.extend(((127, [8, 9, 11], 64), (311, [206, 207, 217], 64)))
    factors_seen = shared = 0
    powers = []
    hits = Counter()
    start = process_time()
    for m, indices, depth in groups:
        values = [1+(29*(FIRST+6*i)**2 << m) for i in indices]
        # It suffices that the cutoff for a proper prime power is below 2^m.
        assert max(values) < (1 << (m+depth+1))
        factors = Counter()
        for n in values:
            local = fmpz(n).factor(trial_limit=3000) if m > 100 else fmpz(n).factor()
            for p, e in local:
                assert p.is_prime()
                factors[int(p)] += e
        assert prod(p**e for p, e in factors.items()) == prod(values)
        factors_seen += len(factors)
        shared += sum(e > 1 for e in factors.values())
        a = prod(values)
        exact = predicted(factors, depth)
        assert sum(exact.values()) == a
        k = 1 << depth
        observed = []
        for power in (1, 2):
            total = sum(count*(d >> m)**power for d, count in exact.items())
            assert total % k == 0
            observed.append((total//k) % k)
        if m > WIDTH:
            exact_tags = predicted(factors, WIDTH)
            total = sum(count*high_tag(d, m) for d, count in exact_tags.items())
            assert total % (1 << WIDTH) == 0
            tagged = recover_tags((total >> WIDTH) % (1 << WIDTH))
            assert decode_two(*observed) == ([tuple(tagged)] if tagged else [])
        powers.append((values, observed, m, indices, k))
    elapsed = process_time()-start
    start = process_time()
    for values, observed, m, indices, k in powers:
        primes = [i for n, i in zip(values, indices, strict=True) if fmpz(n).is_prime()]
        assert observed == [sum((29*(FIRST+6*i)**2)**j for i in primes) % k for j in (1, 2)]
        hits[len(primes)] += 1
        if m > 100:
            assert decode_two(*observed) == ([tuple(primes)] if primes else [])
            print("Factored subset, moments, hits", m, observed, primes)
    print("Factored intervals, distinct components per group summed, repeated", len(groups),
          factors_seen, shared, sorted(hits.items()))
    print("CPU factor profiles vs FLINT primality and comparisons", elapsed, process_time()-start)


def intervals():
    """Evaluate by the cancellation theorem and certified local prime statuses."""
    for m in (127, 311):
        numbers = [1+(29*(FIRST+6*i)**2 << m) for i in range(12)]
        start = process_time()
        flagged = [n for n in numbers if fmpz(n).is_prime()]
        moments = [sum((n >> m)**j for n in flagged) % (1 << 64) for j in (1, 2)]
        tags = sum(high_tag(n, m) for n in flagged)
        locations = recover_tags(tags)
        assert decode_two(*moments) == ([tuple(locations)] if locations else [])
        recovered = prod(numbers[i] for i in locations) % MOD
        classified = process_time()
        direct = [i for i, n in enumerate(numbers) if pow(3, (n-1)//2, n) == n-1]
        end = process_time()
        assert direct == locations == decode(recovered)
        print("Known interval, two moments, 115-bit word, G mod m, labels",
              m, moments, tags, recovered, locations)
        print("CPU FLINT and decoding vs direct Proth", classified-start, end-classified)


def prize_parameters():
    assert Q > SIZE and fmpz(Q).is_prime()
    assert 5*RADIX**4 < 1 << WIDTH
    assert 2*29*LAST**2 < 1 << 64
    assert M == 332192807 and M % 3 == 2 and M > WIDTH
    rng = Random(2026121794)
    for case in range(4096):
        labels = [0, SIZE-1] if case == 0 else sorted(rng.sample(range(SIZE), case % 5))
        word = sum(tag(i) for i in labels)
        assert recover_tags(word) == labels
    print("Planted four-label cases", 4096)
    # Fractional moments. W bounds the number of distinct qualifying factors.
    for depth in (64, WIDTH):
        count = SIZE*(M+63)//(depth+1)
        assert count <= 1 << 49
        # E[d^a] <= exp(2*(2K W)^a/a) with a=1/6 or 1/10.
        reciprocal = 6 if depth == 64 else 10
        exponent = (depth+1+49+reciprocal-1)//reciprocal
        bits = M//reciprocal-3*reciprocal*2**exponent
        print("Depth, factor cap, probability below 2^-b", depth, count, bits)
        assert bits > 29_000_000


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    prize_parameters()
    intervals()
    controls()
    factored_intervals()
    print("Total CPU", process_time()-start)
