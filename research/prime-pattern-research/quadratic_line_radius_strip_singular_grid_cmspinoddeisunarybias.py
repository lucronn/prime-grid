"""Lower bounds on multiplicity bias for simultaneous wheel supports."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial, gcd, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryjoint import PERIOD, branch_group
from structure import primes_through


def signature(n):
    bits = [n % 8 in (3, 5), n % 3 == 2, n % 4 == 3]
    for p in (5, 7, 11, 13):
        bits.append(n % p not in RESIDUES[p])
    return sum(1 << i for i, flag in enumerate(bits) if flag)


RESIDUES = {p: {i*i % p for i in range(1, p)} for p in (5, 7, 11, 13)}


def field_checks():
    counts = Counter(signature(i) for i in range(1, PERIOD, 2) if gcd(i, PERIOD) == 1)
    assert len(counts) == 128 and set(counts.values()) == {180}
    primes = {}
    for p in primes_through(65536):
        if gcd(p, PERIOD) == 1:
            primes.setdefault(signature(p), []).append(p)
    local = omitted = examples = 0
    for branch in range(16):
        group = branch_group(5, branch)
        target = 4+8*branch
        kernel = []
        for mask in counts:
            positive = sum((mask & character).bit_count() % 2 == 0 for character in group)
            assert positive in (32, 64)
            split = positive == 64
            if split:
                kernel.append(mask)
            assert split == (mask in (0, target))
            tests = [1, 2]
            for i in range(4):
                tests.append((8 << i) ^ (4 if branch & (1 << i) else 0))
            for e in range(9):
                supports = all(e % 2 == 0 or (mask & v).bit_count() % 2 == 0 for v in tests)
                ideals = comb(e+63, 63) if split else (0 if e % 2 else comb(e//2+31, 31))
                assert supports == bool(ideals)
                omitted += (split != supports and e > 0)
                local += 1
        assert sum(counts[key] for key in kernel) == 360
        for k in range(5):
            ps = [primes[target][0]]+primes[0][:k]
            assert len(set(ps)) == k+1 and signature(prod(ps)) == target
            splits = [sum((signature(p) & v).bit_count() % 2 == 0 for v in group) for p in ps]
            real = prod(1+int(p % 8 in (1, 7)) for p in ps)//2
            assert real*prod(splits)//64 == 128**k
            for j in range(6):
                norm_choices = prod(2 if signs == 64 else 0 for signs in splits)
                assert real*(norm_choices//2)**j == (2 << j)**k
                examples += 1
    assert omitted > 0
    print("Unit classes per branch, local, lost even powers, examples", sum(counts.values()), local,
          omitted, examples)


def small_controls():
    weights = [F(1, p) for p in (5, 7, 11, 13, 17, 19, 23)]
    s, peak = sum(weights), max(weights)
    for k in range(1, 8):
        exact = factorial(k)*sum(prod(row) for row in combinations(weights, k))
        bound = prod(max(F(0), s-i*peak) for i in range(k))
        assert bound <= exact <= s**k
        if k > 1:
            assert exact < s**k
    print("Symmetric sums checked", len(weights))


def logarithm_down(bits):
    """Lower bound on log(bits/64) from the positive atanh series."""
    exponent = bits.bit_length()-1
    z = F(bits-(1 << exponent), bits+(1 << exponent))
    log_two = F(693147180, 10**9)
    mantissa = 2*sum(z**(2*j+1)/(2*j+1) for j in range(12))
    result = (exponent-6)*log_two+mantissa
    return F(int(result*10**12), 10**12)


def population():
    assert F(360*(45+45+94), 1 << 32) < F(16, 10**6)
    symmetric = []
    for k in range(1, 41):
        bits = 106_000_000//k
        lower = logarithm_down(bits)/64-F(16, 10**6)
        reduced = lower-F(k-1, 1 << 64)
        assert reduced > 0
        symmetric.append(reduced**k/factorial(k))
    half = F(6931, 10**4)
    prime_lower = F(101876214, 170438000)
    print("Unweighted prime lower", float(prime_lower))
    for j in range(7):
        base = 2 << j
        weight = sum(base**k*e for k, e in enumerate(symmetric, start=1))
        ratio = 1+(1-F(1, 1 << 20))*weight
        lower = int(ratio*10**6)
        print("Weight, ratio down 1e-6, probability up 1e-12, trials lower",
              base, lower, -(-10**12//ratio), int((ratio-1)*half)+1)
        if j == 0:
            assert prime_lower*ratio < 1
        if j in (1, 5, 6):
            print("Pass", j, ratio > {1: 2, 5: 100000, 6: 1000000}[j])


if __name__ == "__main__":
    field_checks()
    small_controls()
    population()
