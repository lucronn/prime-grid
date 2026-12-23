"""Test whole intervals of possible divisors and the exact parity of 24 counts."""

from collections import Counter
from math import isqrt, prod
from time import process_time

from flint import ctx, fmpz

from proth_eta_pair_moduli import smooth_exponents
from proth_eta_shift_extract import (
    COUNT, EXPONENT, LIVE, STOP, selected, shift_mask, small_primes,
)

CENTER_BIT = (EXPONENT - 1) // 2
RADIUS_BIT = 83_048_190
LAST = 50
OMEGA_BOUND = (EXPONENT + 28) // 34


def direct(n):
    """Independent floor differences and oriented divisor weights."""
    upper = isqrt(n)
    pairs = sum(n // d - (n - 1) // d for d in range(2, upper + 1))
    word = 0
    for d in range(2, upper + 1):
        if n % d == 0:
            a = d if d % 3 == 1 else n // d
            assert a % 3 == 1
            depth = 0
            while (root := isqrt(a))**2 == a:
                a = root
                depth += 1
            word ^= (2 << depth) - 1
    assert word & 1 == pairs % 2
    return pairs, word


def from_exponents(exponents):
    mask = 0
    for e in exponents:
        mask |= e
    tau = prod(e + 1 for e in exponents)
    assert tau % 2 == 0
    return (mask & ~1) | ((tau // 2 - 1) & 1)


def fold(word):
    """Merge bits 22 and 23. Their simultaneous occurrence exceeds the budget."""
    assert word < (3 << 22)
    return (word & ((1 << 23) - 1)) ^ ((word >> 23) << 22)


def progression(m, size):
    """One shared progression over multiples of d, with power checks at hits."""
    maximum = 1 + ((3 * size - 1) << m)
    words = [0] * size
    hits = 0
    for d in range(5, isqrt(maximum) + 1, 2):
        if d % 3 == 0:
            continue
        residue = (-pow(2, -m, d) - 2) * pow(3, -1, d) % d
        # The first n divisible by d in the progression with n >= d^2.
        minimum = max(0, (d * d - 1 - (2 << m) + (3 << m) - 1) // (3 << m))
        first = minimum + (residue - minimum) % d
        for t in range(first, size, d):
            hits += 1
            words[t] ^= 1
            n = 1 + ((2 + 3 * t) << m)
            power = d * d
            bit = 2
            while n % power == 0:
                words[t] ^= bit
                power *= power
                bit <<= 1
    return words, hits


def check_progressions():
    assert 1 << 23 < OMEGA_BOUND < 1 << 24
    assert STOP >= 1 << 34
    assert OMEGA_BOUND < (3 << 22)
    assert (23 * LIVE + 7) // 8 == 13_796_154
    comparisons = total_pairs = extras = primes = 0
    for m, size in [(5, 2048), (9, 1024), (13, 512)]:
        words, hits = progression(m, size)
        counted = 0
        for t, word in enumerate(words):
            n = 1 + ((2 + 3 * t) << m)
            pairs, oriented = direct(n)
            counted += pairs
            fs = fmpz(n).factor()
            assert word == oriented == from_exponents([int(e) for _, e in fs])
            assert (fold(word) == 0) == bool(fmpz(n).is_prime())
            primes += word == 0
            extras += word != 0 and word % 2 == 0
            comparisons += 1
        assert counted == hits
        total_pairs += hits
    print("Exact controls, pairs, primes, false positives of pair parity",
          comparisons, total_pairs, primes, extras)

    # Each additional bit can occur on its own, even with the roughness cutoff.
    def next_prime(r):
        p = STOP + 1 + ((r - STOP - 1) % 24)
        while not fmpz(p).is_prime():
            p += 24
        return p

    p, q, r = next_prime(17), next_prime(5), next_prime(1)
    assert max(p, q, r) < 1 << 35
    assert from_exponents([1, 1]) == 1
    for j in range(1, 24):
        e = 1 << j
        assert p * pow(q, e, 24) % 24 == 17
        assert from_exponents([1, e]) == 1 << j
        assert 35 * (1 + e) < EXPONENT
        for k in range(1, 24):
            assert (e // (1 << k)) % 2 == (j == k)
        assert fold(from_exponents([1, e])) != 0
    assert 35 * ((1 << 23) + 2) < EXPONENT
    for e in [2, 4, 6, 1 << 21, (1 << 23) - 2, 1 << 23]:
        assert from_exponents([1, e]) == e
        assert from_exponents([1, 1, e]) == e + 1
        assert p * r * pow(q, e, 24) % 24 == 17
    # Folding bit 23 onto bit 21 instead also works by the sum bound.
    # Dropping the high bit altogether would miss e = 2^23.
    assert from_exponents([1, 1 << 23]) % (1 << 23) == 0
    print("Isolated power bits", 23, "bases", p, q, r)
    es = [1] + smooth_exponents()
    result = from_exponents(es)
    assert result == 510
    for j in range(1, 24):
        odd = all((1 + (e >> j)) % 2 for e in es)
        assert odd == (not (result >> j & 1))
    print("Synthetic 100,000,002-digit composite, folded result", fold(result))

    for m in (11, 19, 27):
        start = process_time()
        words, hits = progression(m, 2048)
        elapsed = process_time() - start
        for t, word in enumerate(words):
            n = 1 + ((2 + 3 * t) << m)
            assert (fold(word) == 0) == bool(fmpz(n).is_prime())
        print("Progression exponent, pairs, primes, CPU seconds",
              m, hits, words.count(0), round(elapsed, 5))


def recover(H, D, j):
    """Return the split of D*n at displacement j if there is one."""
    delta = j * j + 4 * D * (j * H - 1)
    root = isqrt(delta)
    if root * root != delta:
        return None
    return D * H + (j - root) // 2, D * H + (j + root) // 2


def check_bands():
    cases = hits = covered = ignored = 0
    for k in range(3, 13, 2):
        H = 1 << k
        for t in range(128):
            D = 2 * (2 + 3 * t)
            n = 1 + D * H**2
            expected = set()
            # Enumerate divisors of D and n separately since gcd(D,n) = 1.
            scales = [a for a in range(1, D + 1) if D % a == 0]
            for d in range(1, isqrt(n) + 1):
                if n % d:
                    continue
                seen = False
                for a in scales:
                    b = D // a
                    u, v = b * d, a * (n // d)
                    j = u + v - 2 * D * H
                    assert j > 0 and j % 3 == 2
                    assert j * d == b * (d - a * H)**2 + a
                    if j <= LAST:
                        expected.add(tuple(sorted((u, v))))
                        seen = True
                if d > 1:
                    covered += seen
                    ignored += not seen
            found = {recover(H, D, j) for j in range(2, LAST + 1, 3)}
            found.discard(None)
            assert found == expected
            hits += len(found)
            cases += 1
    assert hits and ignored
    print("Band controls, D*n splits, proper pairs inside and outside",
          cases, hits, covered, ignored)


def passes(j, p):
    """t-residue classes for which the discriminant can be square."""
    a = 8 * (j * pow(2, CENTER_BIT, p) - 1) % p
    squares = {x * x % p for x in range(p)}
    return bytes((j * j + a * (2 + 3 * t)) % p in squares for t in range(p))


def square_sieve(mask, j):
    primes = [p for p in small_primes(251) if p > 2]
    classes = [0]
    period = 1
    for p in primes[:7]:
        ok = passes(j, p)
        end = period * p
        classes = [s for t in classes for s in range(t, end, period) if ok[s % p]]
        period = end
    survivors = [t for r in classes for t in range(r, COUNT, period) if selected(mask, t)]
    first = len(survivors)
    for p in primes[7:]:
        ok = passes(j, p)
        survivors = [t for t in survivors if ok[t % p]]
        if not survivors:
            return first, p
    raise AssertionError((j, survivors[:5]))


def all_labels(j):
    """Intersect periodic square masks in 16 KiB tiles on the unsieved interval."""
    size = 16_384
    assert COUNT % (8 * size) == 0
    screens = []
    for p in small_primes(199):
        if p <= 3:
            continue
        ok = passes(j, p)
        if not all(ok):
            pattern = sum(ok[t % p] << t for t in range(8 * p))
            row = pattern.to_bytes(p, 'little') * (size // p + 2)
            screens.append((p, row))
    survivors = []
    for start in range(0, COUNT // 8, size):
        state = -1
        for p, row in screens:
            offset = start % p
            state &= int.from_bytes(row[offset:offset + size], 'little')
            if not state:
                break
        while state:
            bit = state & -state
            survivors.append(8 * start + bit.bit_length() - 1)
            state ^= bit
    return survivors


def verify_hit(j, t):
    """Exact signed-power multiplication for the two exceptional factorizations."""
    D = 2 * (2 + 3 * t)
    a = isqrt(D)
    assert a * a == D and a > 1 and a & (a - 1) == 0
    assert j == 2 * a
    k = CENTER_BIT + a.bit_length() - 1
    assert k % 2 == 1 and k > 3
    half = (k + 1) // 2
    product = Counter()
    for i, u in [(0, 1), (k, 1), (half, 1)]:
        for l, v in [(0, 1), (k, 1), (half, -1)]:
            product[i + l] += u * v
    assert product[k] == 2 and product[k + 1] == -1
    product[k] -= 2
    product[k + 1] += 1
    assert {i: v for i, v in product.items() if v} == {0: 1, 2 * k: 1}
    assert 2 * k == EXPONENT + (D // 2).bit_length() - 1
    print("Verified t, k, (k+1)/2", t, k, half)


def full_band(replay_crt=False):
    assert EXPONENT == 2 * CENTER_BIT + 1 and CENTER_BIT % 2 == 1
    assert 2 * RADIUS_BIT + 27 == CENTER_BIT + 4
    assert CENTER_BIT - RADIUS_BIT > 12
    assert 2 * (3 * COUNT - 1) < 3 << 27
    assert 48 * 21**2 * 4096 + 20**2 < 53 * 20**2 * (4096 - 2)
    start = process_time()
    result = [(j, t) for j in range(2, LAST + 1, 3) for t in all_labels(j)]
    print("Original labels, (j,t) survivors, sweep CPU seconds",
          COUNT, result, round(process_time() - start, 4))
    assert result == [(8, 2), (32, 42)]
    mask = shift_mask()
    assert int.from_bytes(mask, 'little').bit_count() == LIVE
    for j, t in result:
        verify_hit(j, t)
        assert not selected(mask, t)
    if replay_crt:
        start = process_time()
        rows = [square_sieve(mask, j) for j in range(2, LAST + 1, 3)]
        print("Survivors through 19 and last prime", rows)
        assert [p for count, p in rows] == [
            131, 113, 97, 79, 101, 101, 83, 101, 89, 97, 103, 103, 89, 97, 109, 107, 103]
        print("CRT check CPU seconds", round(process_time() - start, 4))


if __name__ == "__main__":
    from sys import argv

    ctx.threads = 1
    check_progressions()
    check_bands()
    full_band(replay_crt="--crt" in argv)
