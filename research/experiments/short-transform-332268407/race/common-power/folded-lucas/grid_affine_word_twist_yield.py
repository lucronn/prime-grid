"""Matched reduced tests of Gaussian powers versus ordinary Gaussian shifts."""
from math import log2
from time import process_time

from flint import ctx, fmpz
from gmpy2 import gcd, powmod, primorial

from grid_affine_word_twist_proof import gaussian_power
from grid_parallel_sqactual import gaussian
from grid_strip_holdout import small_primes


ARM = 72
M = 8
CUTS = (3, 31, 251, 4096)
WHEELS = tuple(primorial(c) for c in CUTS)


def matched(left, right, k):
    """Use the same prime norms, orientations, residue mod 12 and near-equal size."""
    a, b = gaussian(left)
    c, d = gaussian(right)
    norm = left*right
    assert norm < 1 << k
    middle = round(k*M+(M-1)*log2(norm)/2)
    for index, (u, v) in enumerate(((b, d), (b, -d), (-b, d), (-b, -d))):
        x, y = a*c-u*v, a*v+c*u
        real, imag = gaussian_power(x << k, y << k, M)
        powered = (1-imag)**2+real**2
        # Pick a unit multiplier for the ordinary shift so its norm is 2 mod 3.
        h = middle+index-2
        r = -y if x % 3 else x
        if (r << h) % 3 == 2:
            r = -r
        ordinary = 1+(r << (h+1))+(norm << (2*h))
        assert h > k and powered % 12 == ordinary % 12 == 5
        assert abs(powered.bit_length()-ordinary.bit_length()) <= 5
        yield powered, ordinary


def evaluate(primes, k):
    seen = set()
    bits = [10**6, 0]
    stats = []
    for _ in range(2):
        stats.append({"prime": 0, "survive": [0]*len(CUTS)})
    for left in primes[:ARM]:
        for right in primes[ARM:]:
            for pair in matched(left, right, k):
                for n, entry in zip(pair, stats, strict=True):
                    assert n not in seen
                    seen.add(n)
                    bits[0] = min(bits[0], n.bit_length())
                    bits[1] = max(bits[1], n.bit_length())
                    for i, wheel in enumerate(WHEELS):
                        if gcd(n, wheel) > 1:
                            break
                        entry["survive"][i] += 1
                    else:
                        passed = powmod(3, n//2, n) == n-1
                        assert passed == bool(fmpz(n).is_prime())
                        entry["prime"] += int(passed)
    assert len(seen) == 8*ARM*ARM
    print("Arms, scale, bits", (primes[0], primes[ARM-1], primes[ARM], primes[-1]), k, bits)
    for name, entry in zip(("powered", "ordinary"), stats, strict=True):
        rates = [round(100*entry["prime"]/s, 4) for s in entry["survive"]]
        print(name, entry, "prime percentages", rates)
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    primes = [p for p in small_primes(5000) if p % 4 == 1]
    print("Common trial cutoffs", CUTS)
    totals = [evaluate(primes[:2*ARM], 24), evaluate(primes[2*ARM:4*ARM], 26)]
    for family in (0, 1):
        hits = sum(s[family]["prime"] for s in totals)
        eligible = [sum(s[family]["survive"][i] for s in totals) for i in range(len(CUTS))]
        print("Combined primes, eligible and rates", hits, eligible, [hits/n for n in eligible])
    print("CPU seconds", round(process_time()-started, 3))
