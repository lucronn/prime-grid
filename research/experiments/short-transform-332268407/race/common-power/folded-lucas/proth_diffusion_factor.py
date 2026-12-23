"""Recover hidden factor bits by exact reverse masking of a relaxed Fermat sieve."""

from array import array
from bisect import bisect_left
from hashlib import sha256
from heapq import merge
from math import isqrt
from random import Random
from time import process_time, perf_counter

from flint import ctx, fmpz


EXPONENTS = (25, 29, 33, 37)
PER_GROUP = 6
MODULI = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)
SQUARES = {p: {i*i % p for i in range(p)} for p in MODULI}


def make_cases():
    """Keep private factors separate. Solvers get only N, m and a public ratio bound."""
    rng = Random(20261219)
    public, private = [], {}
    tried = 0
    for m in EXPONENTS:
        labels = list(range(8192))
        rng.shuffle(labels)
        for t in labels:
            n = 1 + ((6*t+5) << m)
            tried += 1
            factors = fmpz(n).factor()
            if len(factors) != 2 or any(e != 1 for _, e in factors):
                continue
            p, q = sorted(int(x) for x, _ in factors)
            if q > 4*p:
                continue
            assert p*q == n and fmpz(p).is_prime() and fmpz(q).is_prime()
            public.append((n, m))
            private[n] = p
            if len(public) % PER_GROUP == 0:
                break
        else:
            raise RuntimeError(f"Too few qualifying semiprimes at exponent {m}")
    print("Truth generation scanned", tried, "candidates")
    print("Ordered public (N,m) SHA256", sha256(repr(public).encode()).hexdigest(), flush=True)
    return public, private


def interval(n):
    # q/p <= 4 implies sqrt(N) <= (p+q)/2 <= (5/4)sqrt(N).
    return isqrt(n-1)+1, isqrt(25*n)//4


def half_sum_lanes(n, m):
    """All a satisfying a²-N square modulo 2^m, classified by v2(a - sign)."""
    lo, hi = interval(n)
    assert n % (1 << m) == 1 and (hi+1).bit_length()+3 <= m
    for v in range(3, (hi+1).bit_length(), 2):
        modulus = 1 << (v+3)
        residue = 1 + ((5 if v == 3 else 1) << v)
        for sign in (-1, 1):
            first = lo + (sign*residue-lo) % modulus
            if first <= hi:
                yield range(first, hi+1, modulus)


def support(n, m):
    """Intersect the low-bit progressions with each small-prime square condition."""
    blocked = {}
    for p in MODULI:
        blocked[p] = [x for x in range(p) if (x*x-n) % p not in SQUARES[p]]
    labels = []
    initial = 0
    for lane in half_sum_lanes(n, m):
        size = len(lane)
        initial += size
        flags = bytearray([1])*size
        for p, forbidden in blocked.items():
            inverse = pow(lane.step, -1, p)
            for x in forbidden:
                start = (x-lane.start)*inverse % p
                if start < size:
                    flags[start::p] = bytes(1+(size-1-start)//p)
        i = flags.find(b"\x01")
        while i >= 0:
            labels.append(lane[i])
            i = flags.find(b"\x01", i+1)
    return sorted(labels), initial


def draw_prefix(labels, used, rng):
    """Reverse an LSB-first erasure chain, weighting branches by remaining leaves."""
    lo, hi = 0, len(labels)
    decisions = 0
    while hi-lo > 1:
        # The leading bits that agree in the entire interval are deterministic.
        bit = (labels[lo] ^ labels[hi-1]).bit_length()-1
        threshold = (labels[hi-1] >> bit) << bit
        mid = bisect_left(labels, threshold, lo, hi)
        total = hi-lo-used.get((lo, hi), 0)
        left = mid-lo-used.get((lo, mid), 0)
        used[lo, hi] = hi-lo-total+1
        if rng.randrange(total) < left:
            hi = mid
        else:
            lo = mid
        decisions += 1
    assert (lo, hi) not in used
    used[lo, hi] = 1
    return labels[lo], decisions


def lift_factor_bits(n, a):
    """Lift the unordered pair a ± d one low bit at a time, then test its product."""
    difference = a*a-n
    valuation = (difference & -difference).bit_length()-1
    w = valuation//2
    odd_part = difference >> valuation
    assert valuation % 2 == 0 and odd_part % 8 == 1
    # Recover d/2^w modulo a power greater than 2(a-1)/2^w, up to sign.
    bits = ((a-1) >> w).bit_length()+1
    root = 1
    for k in range(3, bits+1):
        if ((odd_part-root*root) >> k) & 1:
            root += 1 << (k-1)
    d = min(root, (1 << bits)-root) << w
    p, q = a-d, a+d
    return (p if p > 1 and p*q == n else None), bits-2


def reverse_sampler(n, m):
    labels, initial = support(n, m)
    rng = Random(20261220+n)
    used = {}
    decisions = lifts = 0
    for attempts in range(1, len(labels)+1):
        a, count = draw_prefix(labels, used, rng)
        decisions += count
        p, steps = lift_factor_bits(n, a)
        lifts += steps
        if p is not None:
            return p, attempts, initial, len(labels), decisions, lifts
    raise AssertionError("Expected a balanced factorization")


def fermat(n, candidates):
    for attempts, a in enumerate(candidates, 1):
        difference = a*a-n
        d = isqrt(difference)
        if d*d == difference:
            return a-d, attempts
    raise AssertionError("Expected a balanced factorization")


def ordinary_fermat(n, m):
    lo, hi = interval(n)
    return fermat(n, range(lo, hi+1))


def power_only(n, m):
    return fermat(n, merge(*half_sum_lanes(n, m)))


def same_sieve(n, m):
    labels, _ = support(n, m)
    return fermat(n, labels)


def trial_table(limit):
    flags = bytearray([1])*((limit+1)//2)
    flags[0] = 0
    for p in range(3, isqrt(limit)+1, 2):
        if flags[p//2]:
            start = p*p//2
            flags[start::p] = bytes(1+(len(flags)-1-start)//p)
    return array("I", (2*i+1 for i, ok in enumerate(flags) if ok))


def odd_trial(n, m):
    lo = (isqrt(n-1)//2 + 1) | 1
    for p in range(lo, isqrt(n)+1, 2):
        if n % p == 0:
            return p, (p-lo)//2+1
    raise AssertionError("Expected a balanced factorization")


def prime_trial(n, primes):
    start = bisect_left(primes, isqrt(n-1)//2 + 1)
    for i in range(start, len(primes)):
        p = primes[i]
        if n % p == 0:
            return p, i-start+1
    raise AssertionError("Expected a balanced factorization")


def flint_factor(n, m):
    return min(int(p) for p, _ in fmpz(n).factor()), 0


def self_check():
    rng = Random(137)
    for t in (0, 1, 8, 38):
        n = 1 + ((6*t+5) << 25)
        lo, hi = interval(n)
        expected = []
        for a in range(lo, hi+1):
            delta = a*a-n
            v = (delta & -delta).bit_length()-1
            if v % 2 or (delta >> v) % 8 != 1:
                continue
            expected.append(a)
            p, _ = lift_factor_bits(n, a)
            d = isqrt(delta)
            assert p == (a-d if d*d == delta else None)
        assert expected == list(merge(*half_sum_lanes(n, 25)))
        filtered = [a for a in expected if all((a*a-n) % p in SQUARES[p] for p in MODULI)]
        assert filtered == support(n, 25)[0]
    labels = sorted(rng.sample(range(1 << 24), 500))
    used = {}
    assert sorted(draw_prefix(labels, used, rng)[0] for _ in labels) == labels


def run():
    ctx.threads = 1
    wall, cpu = perf_counter(), process_time()
    self_check()
    public, private = make_cases()
    before = process_time()
    primes = trial_table(isqrt(max(n for n, _ in public)))
    print("Shared trial prime count/setup CPU", len(primes), process_time()-before, flush=True)
    methods = (reverse_sampler, same_sieve, power_only, ordinary_fermat, prime_trial,
               odd_trial, flint_factor)
    for m in EXPONENTS:
        cases = [n for n, exp in public if exp == m]
        print("Exponent", m, "bit lengths", [n.bit_length() for n in cases], flush=True)
        for method in methods:
            arg = primes if method is prime_trial else m
            before = process_time()
            results = [method(n, arg) for n in cases]
            elapsed = process_time()-before
            assert all(result[0] == private[n] for n, result in zip(cases, results))
            totals = [sum(column) for column in list(zip(*results))[1:]]
            print(method.__name__, *totals, "CPU", round(elapsed, 7), flush=True)
    print("Total CPU, elapsed", process_time()-cpu, perf_counter()-wall)


if __name__ == "__main__":
    run()
