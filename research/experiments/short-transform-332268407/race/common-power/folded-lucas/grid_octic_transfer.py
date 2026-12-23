"""Check a level-21 identity and a binary transfer bound on a relaxed domain."""
from collections import Counter
from math import isqrt
from time import process_time

import numpy as np
from flint import ctx, fmpz, fmpz_poly

from grid_octic import R, small_primes
from grid_octic_layers import END
from grid_octic_row import divisors
from grid_octic_shift import sums


def alpha(n):
    return (0, 1, -1)[n % 3]


def beta(n):
    return (0, 1, 1, -1, 1, -1, -1)[n % 7]


def theta(delta, limit):
    """Count 4n=(2x+y)^2+delta*y^2 independently of divisor sums."""
    coefficients = [0]*(limit+1)
    radius = isqrt(4*limit//delta)
    for y in range(-radius, radius+1):
        bound = isqrt(4*limit - delta*y*y)
        for u in range(-bound + (bound+y) % 2, bound+1, 2):
            coefficients[(u*u+delta*y*y)//4] += 1
    return fmpz_poly(coefficients)


def level_check(limit=8192):
    def chi(n):
        return alpha(n)*beta(n)

    assert sum(chi(i)*i*i for i in range(21)) == 168
    assert 2*(21*4*8//(3*7))//12 == 5
    product = theta(3, limit)*theta(7, limit)
    ordinary = [0]*(limit+1)
    rhs = [2]+[0]*limit
    for d in range(1, limit+1):
        for j in range(1, limit//d+1):
            ordinary[d*j] += chi(d)*d
            rhs[d*j] += d*(-chi(d) + 21*chi(j)
                           + 3*alpha(j)*beta(d) - 7*beta(j)*alpha(d))
    assert all(2*product[i] == rhs[i] for i in range(limit+1))
    selected = [n for n in range(1, limit+1) if alpha(n) == 1 and beta(n) == -1]
    assert all(product[n] == -6*ordinary[n] for n in selected)
    print("Sturm coefficients and longer checks",
          [int(product[j]) for j in range(6)], limit+1, len(selected))


def count_screen():
    """Segmented sieve over q=48j+r, j>=1. This counts the tested primes."""
    counts = []
    block = 1 << 22
    primes = [(p, pow(48, -1, p)) for p in small_primes(isqrt(END)) if p > 3]
    for r in (1, 7):
        count = 0
        stop = (END-r)//48+1
        for start in range(1, stop, block):
            end = min(stop, start+block)
            alive = np.ones(end-start, dtype=bool)
            for p, inverse in primes:
                first = max(start, (p*p-r+47)//48)
                if first >= end:
                    break
                first += (-r*inverse-first) % p
                alive[first-start::p] = False
            count += int(alive.sum())
        counts.append(count)
    assert counts == [12_655_643, 12_657_875]
    print("Tested primes in each class", counts)
    return sum(counts)


def bounds(screen_count):
    p, k, m = 4_294_967_857, 3*R+3, 41_524_168
    assert fmpz(p).is_prime() and p > END
    assert p % 96 == 49 and p % 7 == 5 and (1 << 32) < p < (1 << 33)
    assert k+m == 166_096_393
    lower_bits = 32 + 2*(k-1+m)
    assert 332_192_809 + 7 == lower_bits
    assert 33 + 2*(k+m) == 332_192_809 + 10
    assert k >= m+2 and 21*p*p < (1 << 69)
    assert p//48 < 1 << 27 and 1 + 27*0.694 < 20
    assert screen_count+1 < 1 << 25
    assert (43*42*(screen_count+1)).bit_length() <= m
    assert 43*7 < 1 << 9
    exponent = m-9-69-screen_count
    assert exponent == 16_210_572
    print("Cut, log2 diagonal size and screened width bounds", k+m, m-78, exponent)


def scaled_matrix():
    """A short spliced matrix, with direct ordinary divisor sums on each entry."""
    p, k, m = 241, 4, 31
    cut = 1 << (k+m)
    screen = (97, 103, 151, 193)
    entries = []
    for i in range((1 << (m-1))//(21*p*p)):
        target = 1 + 2*21*p*p*i
        # Lift (241*(1+8t)^2-1)/16 to the chosen low word.
        t = 0
        for b in range(m):
            if (15+p*t+4*p*t*t-target) & (1 << b):
                t += 1 << b
        x = 1 + 8*(t+(1 << m))
        n = p*x*x
        assert (n-1)//16 % (1 << m) == target
        if n % 21 != 19 or x % p == 0 or any(n % q == 0 for q in screen):
            continue
        entries.append(divmod(n, cut))
        if len(entries) == 16:
            break
    assert len(entries) == len(set(low for _, low in entries)) == 16
    assert len({low % (21*p*p) for _, low in entries}) == 1
    rejected = 0
    for i, (high, _) in enumerate(entries):
        for j, (_, low) in enumerate(entries):
            n = high*cut + low
            assert n % 21 == 19 and n % 32 == 17 and n % p == 0 and n % (p*p)
            assert (isqrt(n//p)**2 == n//p) == (i == j)
            if any(n % q == 0 for q in screen):
                rejected += 1
                assert i != j
            factors = Counter({int(q): int(e) for q, e in fmpz(n).factor()})
            ds = divisors(factors)
            ordinary, _, slope = sums(ds, n, k)
            even = sum(alpha(d)*beta(d)*d for d in ds)
            assert ordinary % 32 == even % 32 == 16*(i == j)
            assert slope % 2 == int(i == j)
    assert rejected
    print("Scaled entries and masked off-diagonals", len(entries)**2, rejected)


def main():
    ctx.threads = 1
    start = process_time()
    level_check()
    bounds(count_screen())
    scaled_matrix()
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
