"""Digit ranks of a Möbius-filtered Bernoulli window over the actual wheel."""
from functools import cache
from math import gcd, prod
from time import process_time

from flint import ctx, fmpq, fmpz, nmod_mat

from grid_strip_holdout import small_primes
from grid_subset_round import COUNT, LIMIT, M, Q, build, wheel


def mobius_pairs(n):
    """All (e, mu(n/e)) with e | n for small odd n."""
    pairs = [(1, 1)]
    remaining = n
    p = 3
    while p*p <= remaining:
        if remaining % p == 0:
            power = 1
            while remaining % p == 0:
                power *= p
                remaining //= p
            powers = [1]
            while powers[-1] < power:
                powers.append(powers[-1]*p)
            signs = [(a, int(a == power)-int(a*p == power)) for a in powers]
            pairs = [(e*a, mu*sign) for e, mu in pairs for a, sign in signs]
        p += 2
    if remaining > 1:
        pairs = [(e*a, mu*sign) for e, mu in pairs for a, sign in ((1, -1), (remaining, 1))]
    assert max(e for e, _ in pairs) == n
    return pairs


def nearest(value):
    return int((value+fmpq(1, 2)).floor())


def exact():
    """R = 1. Evaluate actual Bernoulli rationals without using pole data."""
    k = 5**3

    @cache
    def difference(e):
        return fmpq.bernoulli(256*e)-fmpq.bernoulli(128*e)

    hits = 0
    for c in range(1, 128, 2):
        s = 256*c
        z = sum(mu*difference(e) for e, mu in mobius_pairs(c) if mu)
        signal = (s-s % k)*z
        hit = int(fmpz(s+1).is_prime())
        assert nearest(signal) % k == -hit % k
        assert signal-nearest(signal) == fmpq(hit*(1+s % k), s+1)
        hits += hit
    print("Exact Bernoulli windows and hits", len(range(1, 128, 2)), hits)


def crt(residues):
    stride = prod(residues)
    total = 0
    for p, residue in residues.items():
        other = stride//p
        total += residue*other*pow(other, -1, p)
    return total % stride


def suffix_size(radix, primes):
    stride = 2*prod(primes)
    length, base = 0, 1
    while base < (2 if radix == 2 else 4)*stride:
        length += 1
        base *= radix
    return stride, length, base


def suffix(mask, primes, radix, m):
    stride, _, base = suffix_size(radix, primes)
    residues = {p: (mask >> j) & 1 for j, p in enumerate(primes)}
    residues[2] = 1
    z = base-stride+(crt(residues)-base) % stride
    if (1+pow(2, m, radix)*z) % radix == 0:
        z -= stride
    assert (1+pow(2, m, radix)*z) % radix
    assert base <= 2*z < 2*base
    assert all(z % p == r for p, r in residues.items())
    return z


def diagonal(mask, primes, m):
    """Desired c modulo each shared prime, assuming R = 1 modulo it."""
    return {p: (2*((mask >> j) & 1)-1-pow(2, -m, p)) % p
            for j, p in enumerate(primes)}


def toy(radix):
    # One factor R. All five exponents are allowed and the count is below Q.
    m, q, r = 72, 13, 120121
    k = q**3
    assert fmpz(r).is_prime() and 10*(r**4+k) < 1 << m
    primes = [p for p in (3, 5, 7, 11, 13) if p != radix]
    assert all(r % p == 1 for p in [q, *primes])
    _, length, base = suffix_size(radix, primes)
    n = 1 << len(primes)
    words = [suffix(i, primes, radix, m) for i in range(n)]
    u_values = [r**i for i in range(5)]

    @cache
    def principal(d):
        return -sum((fmpq(1, p) for u in u_values
                     if fmpz(p := 1+((d*u) << m)).is_prime()), fmpq(0))

    @cache
    def difference(e):
        return sum(principal(d) for d, _ in mobius_pairs(e))

    matrix = []
    windows = 0
    largest = 0
    for i, z in enumerate(words):
        residues = diagonal(i, primes, m)
        if radix != 2:
            residues[2] = 1
        period = prod(residues)
        x = (crt(residues)-z)*pow(base, -1, period) % period
        for _ in range(5000):
            c = base*x+z
            if all((base*x+w) % r for w in words) and fmpz(1+((c*r**4) << m)).is_prime():
                break
            x += period
        else:
            raise AssertionError("Missing reduced diagonal prime")
        row = []
        for j, w in enumerate(words):
            c = base*x+w
            largest = max(largest, c)
            assert c % 2 and gcd(c, r) == 1
            hits = [u for u in u_values if fmpz(1+((c*u) << m)).is_prime()]
            assert bool(hits) == (i == j)
            if i != j:
                blocker = primes[((i ^ j) & -(i ^ j)).bit_length()-1]
                assert all((1+((c*u) << m)) % blocker == 0 for u in u_values)
            if i == j or i == 0:
                total = sum(mu*difference(e) for e, mu in mobius_pairs(c) if mu)
                s = (c*r**4) << m
                rounded = nearest((s-s % k)*total)
                assert rounded % k == -sum(r**4//u for u in hits) % k
                assert -rounded % q == len(hits)
                windows += 1
            row.append(len(hits))
        matrix.append(row)
    rank = nmod_mat(matrix, q).rank()
    assert rank == n
    print("Toy radix, suffix digits, entries, rank, pole windows, max c bits",
          radix, length, n*n, rank, windows, largest.bit_length())


def production():
    factors, primes = build()
    _, owned = wheel()
    shared = [p for p in [*primes, Q] if p != 2 and all(p not in own for own in owned)]
    assert gcd(*(f-1 for f in factors)) == 2*prod(shared)
    assert 1 << COUNT < Q
    r = prod(factors)
    assert (2*5**COUNT*(r**4+Q**3)).bit_length() < M
    fixed = prod(set(primes).union(small_primes(LIMIT)))
    assert gcd(1+pow(2, M, fixed)*pow(r, 4, fixed), fixed) == 1
    print("Top label survives through", LIMIT)
    for radix in (2, Q):
        usable = [p for p in shared if p != radix]
        _, length, base = suffix_size(radix, usable)
        assert base < min(factors)
        assert all((1+pow(2, M, p)*pow(r, 4, p)) % p
                   for group in owned for p in group)
        for mask in (0, (1 << len(usable))-1):
            z = suffix(mask, usable, radix, M)
            for i, (p, target) in enumerate(diagonal(mask, usable, M).items()):
                flipped = suffix(mask ^ (1 << i), usable, radix, M)
                assert (1+pow(2, M, p)*target) % p
                assert (1+pow(2, M, p)*(target+flipped-z)) % p == 0
        print("Production radix, suffix digits, rank exponent",
              radix, length, len(usable))


if __name__ == "__main__":
    start = process_time()
    ctx.threads = 1
    exact()
    toy(2)
    toy(13)
    production()
    print("CPU seconds", round(process_time()-start, 3))
