"""Binary correlations of the GFN tripling phase by small reciprocal floor sums."""

from collections import Counter
from math import gcd

from gmpy2 import is_power, powmod

from gfn_carry_period import is_prime
from gfn_base_twists import SIEVE, predecessor
from quadratic_line_radius_strip_singular_bridge import floor_sum


def interval(lo, hi, multiplier, modulus):
    if hi <= lo:
        return 0
    return floor_sum(hi-lo, modulus, multiplier, lo*multiplier)


def literal_term(n, a):
    lo = n//3+1
    hi = n//2+1
    return (interval(lo, hi, 3*a, n) - interval(lo, hi, a, n)) % 2


def reciprocal(multiplier, first, second):
    """Retain only the reciprocal floors. The original N is always 1 mod 4."""
    a = multiplier * first
    n = first*second + 1
    high = (3*a+1)//2
    total = interval(a+1, high, n, 3*a)
    thirds = interval(a//3+1, (a+1)//2, n, a)
    return (total-thirds) % 2


def orbit_mask(base, length):
    n = base**length+1
    mask = bytearray(n)
    representatives = []
    seen = bytearray(n)
    for x in range(1, n):
        if seen[x]:
            continue
        representatives.append(x)
        orbit = []
        y = x
        for _ in range(2*length):
            orbit.append(y)
            seen[y] = 1
            y = base*y % n
        parity = sum(n < 3*z < 2*n for z in orbit[:length]) % 2
        for z in orbit:
            mask[z] = parity
    return mask, representatives


def direct(data, multiplier):
    mask, representatives = data
    n = len(mask)
    return sum(mask[x]*mask[multiplier*x % n] for x in representatives) % 2


def explicit(base, length, multiplier, counts):
    n = base**length + 1
    modulus = 6*multiplier
    result = 0
    for i in range(length):
        first, second = base**i, base**(length-i)
        a = multiplier*first
        expected = literal_term(n, a)
        assert reciprocal(multiplier, first, second) == expected
        left, right = first % modulus, second % modulus
        assert reciprocal(multiplier, left, right) == expected
        counts["rotations"] += 1
        small = 2*multiplier
        counts["drop_three"] += reciprocal(multiplier, first % small, second % small) != expected
        counts["endpoint"] += (a % 2) * (((left*right+1)//2) % 2)
        result ^= expected
    return result


def period(base, modulus):
    value = base % modulus
    step = 1
    while value != 1:
        value = value*base % modulus
        step += 1
        assert step <= modulus
    return step


def folded(base, length, multiplier, counts):
    """Pair off entire periods, with the i=0 endpoint handled separately."""
    modulus = 6*multiplier
    value = reciprocal(multiplier, 1, pow(base, length, modulus))
    size = min(length-1, period(base, 3*multiplier))
    turns, tail = divmod(length-1, size)
    lo, hi = (tail, size) if turns % 2 else (0, tail)
    counts["folded"] += hi-lo+1
    for i in range(lo+1, hi+1):
        left = pow(base, i, modulus)
        right = pow(base, length-i, modulus)
        value ^= reciprocal(multiplier, left, right)
    return value


def panels():
    counts = Counter()
    for length, limit in ((2, 96), (4, 28), (8, 4)):
        for base in range(2, limit+1, 2):
            if base % 3 == 0:
                continue
            data = orbit_mask(base, length)
            n = len(data[0])
            counts["primes" if is_prime(n) else "composites"] += 1
            assert direct(data, 1) == 1
            for m in [3**k for k in range(1, 7)]+[15, 21, 33, 45, 63]:
                if gcd(m, base) != 1:
                    continue
                result = direct(data, m)
                assert result == explicit(base, length, m, counts)
                assert result == folded(base, length, m, counts)
                if gcd(m, n) == 1:
                    assert result == direct(data, pow(m, -1, n))
                    counts["symmetry"] += 1
                counts["literal"] += 1
    for length in (16, 32, 64, 128):
        for base in (14, 38, 52, 76, 94, 130):
            for k in range(1, 13):
                m = 3**k
                assert explicit(base, length, m, counts) == folded(base, length, m, counts)
                counts["long"] += 1
    print("Controls", dict(counts))
    assert counts["drop_three"] and counts["endpoint"]


def difference_rank(values):
    basis = {}
    for x in values:
        word = x ^ values[0]
        while word:
            lead = word.bit_length()
            if lead not in basis:
                basis[lead] = word
                break
            word ^= basis[lead]
    return len(basis)


def physical():
    counts = Counter()
    length = 1 << 23
    previous = {}
    for k in range(1, 6):
        multiplier = 3**k
        modulus = 6*multiplier
        values = {}
        groups = {}
        for base in range(2, modulus, 2):
            if base % 3 == 0:
                continue
            key = base % (modulus//3)
            bit = folded(base, length, multiplier, counts)
            values[base] = (previous.get(key, 0) << 1) | bit
            groups.setdefault(key, set()).add(bit)
        words = Counter(values.values())
        if k == 2:
            print("First two lags", {word: sorted(b for b, w in values.items() if w == word)
                                      for word in words})
        if k == 3:
            lookup = values.copy()
        changed = sum(len(bits) > 1 for bits in groups.values())
        print("Physical", k, len(values), len(words), min(words.values()), max(words.values()),
              difference_rank(list(words)), changed, len(groups), counts["folded"])
        previous = values
    assert set(words) == {i for i in range(32) if i >> 3 != 2}
    return lookup


def support(lookup):
    length = 32
    assert ((1 << 23) - length) % 108 == 0
    examples = {}
    counts = Counter()
    assert len(set(lookup.values())) == 6
    for d in range(3_000_001, 3_100_000, 2):
        if d % 3 == 0 or is_power(d):
            continue
        base = 16*d
        word = lookup[base % 162]
        if word in examples and word+8 in examples:
            continue
        n = base**length + 1
        counts["screened"] += 1
        if gcd(n, SIEVE) > 1:
            continue
        counts["tested"] += 1
        passed = powmod(3, (n-1)//2, n) == n-1
        if passed and not predecessor(n, base):
            counts["unresolved"] += 1
            continue
        index = word + 8*int(passed)
        if index in examples:
            continue
        replay = 0
        for m in (3, 9, 27):
            bit = sum(literal_term(n, m*base**i) for i in range(length)) % 2
            replay = 2*replay + bit
        assert replay == word
        examples[index] = d
        if len(examples) == 12:
            break
    print("Support", dict(counts))
    for word in sorted(set(lookup.values())):
        print(format(word, "03b"), examples.get(word+8), examples.get(word))
    assert len(examples) == 12


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with checks enabled")
    panels()
    support(physical())
