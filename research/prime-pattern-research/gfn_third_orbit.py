"""Count full and surviving base orbits for folded unit-sum parity."""

from collections import Counter
from itertools import combinations
from math import ceil, exp, expm1, gcd, isqrt, log1p


def cube_signed_words(base, length):
    """Trace on the symmetric subspace minus the antisymmetric trace."""
    epsilon = 1 if base % 3 == 1 else -1
    trace = (epsilon - base) // 3
    previous, current = 2, trace
    for _ in range(2, length + 1):
        previous, current = current, trace * current + epsilon * base * previous
    return current - 1


def effective_weights(half):
    if half == 6:
        # A weight and its complement have equal parity on each orbit.
        return set(range(1 << (half - 1)))
    weights = {(1 << size) - 1 for size in range(half + 1)}
    for size in (1, 2):
        for subset in combinations(range(half), size):
            weights.add(sum(1 << i for i in subset))
    return weights


def orbit_counts(base, length):
    n = base**length + 1
    order = 2 * length
    modulus = 3 * order
    half = modulus // 2
    cube = sum(1 << i for i in range(0, modulus, 3))
    bins = [(-n * i) % modulus for i in range(modulus)]
    pair = [(1 << bins[i]) ^ (1 << bins[-1-i]) for i in range(half)]
    seen = bytearray(n)
    all_counts = Counter()
    unit_counts = Counter()
    cube_support = 0
    folded = 0
    for start in range(1, n):
        if seen[start]:
            continue
        u = start
        x = modulus * start % n
        direct = pulled = word = 0
        for i in range(order):
            assert not seen[u]
            seen[u] = 1
            direct ^= 1 << (x % modulus)
            if i < length:
                k = modulus * u // n
                index = min(k, modulus - 1 - k)
                word ^= 1 << index
                pulled ^= pair[index]
            # Rotate the digits of u-1 and complement the incoming digit.
            top, tail = divmod(u - 1, (n - 1) // base)
            u = base * tail + base - top
            x = base * x % n
        assert u == start and x == modulus * start % n
        assert direct == pulled and word.bit_count() % 2 == 0
        cube_support += (direct & cube).bit_count() % 2
        all_counts[word] += 1
        if gcd(start, n) == 1:
            unit_counts[word] += 1
            folded ^= direct

    assert all_counts.total() * order == n - 1
    assert n - 1 - 2 * order * cube_support == cube_signed_words(base, length)
    prime = all(n % d for d in range(2, isqrt(n) + 1))
    prime_word = (1 << modulus) - (1 << (order + 1)) + 1
    assert folded == (prime_word if prime else 0)
    assert (folded & cube).bit_count() % 2 == prime
    weights = effective_weights(half)
    weights.add(sum(1 << i for i in range(half) if bins[i] % 3 != 1))
    for weight in weights:
        count = sum(v for w, v in all_counts.items() if (w & weight).bit_count() % 2)
        units = sum(v for w, v in unit_counts.items() if (w & weight).bit_count() % 2)
        direct_weight = sum(1 << bins[i] for i in range(half) if weight >> i & 1)
        assert units % 2 == (folded & direct_weight).bit_count() % 2
        assert count - units <= all_counts.total() - unit_counts.total()
        size = min(weight.bit_count(), half - weight.bit_count())
        if not size:
            assert count == 0
            continue
        t = length if size == 1 else ceil(2 * length / size)
        ideal = (1 - (1 - 4 * size / modulus)**t) / 2
        error = 4 * size * t / base
        if t < length:
            error += 4 * size / (base - 1)
        rate = count / all_counts.total()
        assert rate >= ideal - error - 1e-14
        if t == length:
            assert rate <= ideal + error + 1e-14
    return Counter(fields=1, primes=int(prime), weights=len(weights), words=n - 1,
                   orbits=all_counts.total(), units=unit_counts.total(), cube=cube_support)


def physical():
    length = 2**23
    base = 16 * 237377 * 219468
    assert 2**39 < base < 16 * 247389 * 228725 < 2**40
    nonunit = (40 * length + 1) / (40 * 2**40)
    single = -expm1(length * log1p(-2 / (3 * length))) / 2
    error = 4 * length / base
    multiple = (1 - exp(-4 / 3)) / 2 - 20 * length / (base - 1)
    print("Minimum B, nonunit cap", base, nonunit)
    print("One active pair, unit lower and all upper", single - error - nonunit, single + error)
    print("Two or more pairs, unit lower", multiple - nonunit)
    assert single - error - nonunit > .243
    assert single + error < 1/3 < multiple - nonunit


if __name__ == "__main__":
    for exponent, bases in [(2, range(4, 129, 4)), (2, [256, 512]), (8, [2, 4])]:
        results = Counter()
        for b in bases:
            if b % 3:
                results.update(orbit_counts(b, exponent))
        print("L", exponent, dict(results))
    physical()
