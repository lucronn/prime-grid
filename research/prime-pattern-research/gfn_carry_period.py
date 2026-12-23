"""Small exact controls for the phase of tripling on generalized Fermat words."""

from collections import Counter
from math import gcd, isqrt


def is_prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n) + 1))


def margins():
    length = 1 << 23
    base = 1 << 39
    assert 40 * (base - 136*length - 34) > 34*base
    # (3L+8L²) B^(-L/2) < B^(-2) already follows with L/2 replaced by 4.
    assert 3*length + 8*length**2 < base**2
    assert 4 * (15*(base-1)-64) * base**2 > 16*(3*base+1)*(base**2-1)
    assert 314 + 400*141 < 181*314 and 181**2 < 1 << 15
    assert 334 - length//2 < -300 and 2 + 40*length < 1 << 29
    assert 4*length * (2**-110 + 8*2**-90 + 2**-105) + 2**-100 < 2**-60
    assert 1/2 - 1/(base-1) - 2**-20 > 1/3
    axes = [r for r in range(5, 2018) if is_prime(r)]
    special = [r for r in axes if pow(2, r-1, r*r) == 1]
    assert all(pow(2, r-1, r**3) != 1 for r in special)
    assert len(axes) == 304
    odd_bits = 29 * (length-(length+2)//3) - 333
    assert odd_bits >= 9*(18019912+22)
    print("Margins OK, odd bits, prime axes, exceptional lifts", odd_bits, len(axes), special)


def phase(base, length):
    """Return carry parity, starting at the least significant digit."""
    n = base**length + 1
    result = bytearray(n)
    for x in range(1, n):
        wrapped, target = divmod(3*x, n)
        carry = 2 - wrapped
        word = x - 1
        output = target - 1
        parity = digits = intervals = 0
        rotation = x
        for _ in range(length):
            word, digit = divmod(word, base)
            output, expected = divmod(output, base)
            parity ^= carry & 1
            carry, actual = divmod(3*digit + carry, base)
            assert expected == actual
            digits ^= (digit ^ expected) & 1
            intervals ^= int(n < 3*rotation < 2*n)
            rotation = rotation * base % n
        assert rotation == n-x and wrapped == carry
        assert digits == parity == intervals
        result[x] = parity
    assert all(result[x] == result[base*x % n] for x in range(n))
    return result


def binary_gcd(a, b):
    while b:
        if a.bit_length() < b.bit_length():
            a, b = b, a
        a ^= b << (a.bit_length()-b.bit_length())
        a, b = b, a
    return a


def period(word):
    bits = bytes(word)
    return (bits + bits).find(bits, 1)


def trajectories(base, length, w, stats, examples):
    n = len(w)
    prime = is_prime(n)
    times = 2*length
    seen = bytearray(n)
    stats[prime, "inputs"] += 1
    for x in range(1, n):
        if seen[x]:
            continue
        positions = {x*pow(base, j, n) % n: j for j in range(times)}
        assert len(positions) == times
        y = x
        bits = bytearray()
        while True:
            bits.append(w[y])
            z = y
            for _ in range(times):
                assert not seen[z]
                seen[z] = 1
                z = z*base % n
            y = 3*y % n
            if y in positions:
                break
        assert sum(bits) % 2 == positions[y] % 2
        size = len(bits)
        short = period(bits)
        assert size % short == 0
        stats[prime, "cycles"] += 1
        if short < size:
            stats[prime, "short"] += 1
            examples.setdefault(("short", prime), (base, length, x, size, short))
        if prime:
            assert sum(bits) % 2 == 1
            assert (size // short) % 2 == 1
            if size <= 4096:
                numerator = sum(bit << i for i, bit in enumerate(bits))
                common = binary_gcd((1 << size) | 1, numerator)
                rank = size + 1 - common.bit_length()
                assert rank >= (size & -size)
                stats[prime, "ranks"] += 1
    assert all(seen[1:])


def all_shifts(base, length, w, stats, examples):
    n = len(w)
    rotations = {pow(base, j, n) for j in range(2*length)}
    one = sum(w[x] ^ w[(x+1) % n] for x in range(n))
    assert one*(base-1) < 2*n
    packed = int.from_bytes(w, "little")
    doubled = packed | (packed << (8*n))
    mask = (1 << (8*n)) - 1
    for u in range(1, n):
        additive = (packed ^ ((doubled >> (8*u)) & mask)).bit_count()
        stats["additive"] += 1
        # p_i has denominator 3N. Test both lower bounds independently.
        p = sum(2*min(3*min(y, n-y), n)
                for y in (u*pow(base, j, n) % n for j in range(length)))
        denom = 3*n
        scale = base**(length//2)
        left = additive * 3*denom * (base-1) * scale
        right = (p*(denom-p)*(base-1) - 4*p*denom)*scale
        right -= (3*length+8*length**2)*denom**2*(base-1)
        assert left >= right
        if 16*p >= denom:
            assert 34*base*additive >= n*base - 136*length*n - 34*base
        if u not in rotations and base*additive <= 3*n:
            stats["small_gap"] += 1
            examples.setdefault("small_gap", (base, length, u, additive, n))
        if gcd(u, n) == 1:
            changed = sum(w[x] ^ w[u*x % n] for x in range(n))
            assert abs(additive - one) <= 2*changed
            stats["units"] += 1
            if not changed and u not in rotations:
                stats["extra"] += 1
                examples.setdefault("extra", (base, length, u, n))


def panel():
    stats = Counter()
    examples = {}
    for length, bound, shift_limit in ((2, 128, 40), (4, 16, 8), (8, 4, 0)):
        for base in range(2, bound+1, 2):
            if base % 3 == 0:
                continue
            w = phase(base, length)
            stats["words"] += len(w) - 1
            trajectories(base, length, w, stats, examples)
            if base <= shift_limit:
                all_shifts(base, length, w, stats, examples)
    print(dict(stats), examples)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with checks enabled")
    margins()
    panel()
