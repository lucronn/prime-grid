"""Integer bounds and small rectangular controls for occupied divisor rows."""

from cmath import exp
from math import comb, gcd, isqrt, pi


def ceil_div(a, b):
    return -(-a // b)


def rectangle_by_products(j, modulus):
    """Enumerate admissible products and divide by all possible first factors."""
    raw = set()
    for multiplier in range(4 * j * j // modulus, ceil_div(16 * j * j, modulus)):
        product = 1 + modulus * multiplier
        lower = max(j, product // (8 * j) + 1)
        upper = min(2 * j, product // (4 * j) + 1)
        for a in range(lower, upper):
            if product % a == 0:
                raw.add((a, product // a))
    return raw


def rectangle_by_inverse(j, modulus, common):
    """Force common | A,B by scaling both intervals and changing the target."""
    if gcd(common, 3 * modulus) != 1:
        return set()
    target = 1 + modulus * pow(modulus, -1, 3)
    scaled_target = target * pow(common**2, -1, 3 * modulus)
    pairs = set()
    for a in range(ceil_div(j, common), ceil_div(2 * j, common)):
        if gcd(a, 3 * modulus) == 1:
            b = scaled_target * pow(a, -1, 3 * modulus) % (3 * modulus)
            if 4 * j <= common * b < 8 * j:
                pairs.add((common * a, common * b))
    return pairs


def controls():
    misses = 0
    dropped = 0
    for shift in (6, 7, 10):
        j = 5 << shift
        for r in (1, 2):
            modulus = j * 8 * 7**r
            raw = rectangle_by_products(j, modulus)
            admissible = {(a, b) for a, b in raw if a * b % 3 == 2}
            assert admissible == rectangle_by_inverse(j, modulus, 1)
            assert len({a % j for a, b in admissible}) == len(admissible)
            shared = set()
            for common in range(2, 2 * j):
                forced = rectangle_by_inverse(j, modulus, common)
                assert forced == {(a, b) for a, b in admissible if gcd(a, b) % common == 0}
                shared.update(forced)
            clean = {(a, b) for a, b in admissible if gcd(a, b) == 1}
            assert admissible - shared == clean
            misses += len(raw - admissible)
            dropped += len(shared)
            print("shift, r, raw, mod 3, coprime", shift, r, len(raw), len(admissible), len(clean))
    assert misses and dropped
    for moment in (2, 7, 13, 15):
        for exponent in range(201):
            assert (exponent + 1) ** moment <= comb(exponent + 2**moment - 1, exponent)


def complete_sums():
    def phi(n):
        return sum(gcd(x, n) == 1 for x in range(n))

    def kloosterman(modulus, a, b):
        if modulus == 1:
            return 1
        return sum(exp(2j * pi * ((a * x + b * pow(x, -1, modulus)) % modulus) / modulus)
                   for x in range(1, modulus) if gcd(x, modulus) == 1)

    cases = 0
    for modulus in (12, 20, 45, 56):
        for a in range(modulus):
            for b in range(modulus):
                common = gcd(a, b, modulus)
                reduced = modulus // common
                original = kloosterman(modulus, a, b)
                primitive = kloosterman(reduced, 1, (a // common) * (b // common))
                assert abs(original - phi(modulus) * primitive / phi(reduced)) < 1e-8
                cases += 1
    for odd in (1, 3, 5, 9, 15, 25, 35, 45, 81):
        second = sum(abs(kloosterman(odd, 1, b))**2 for b in range(odd))
        assert abs(second - odd * phi(odd)) < 1e-8
    for shift in range(9):
        binary = 2**shift
        for b in range(binary):
            assert abs(kloosterman(binary, 1, b))**2 <= 64 * binary
    print("primitive reductions, odd moments, binary sums", cases, 9, 511)


M = 332_192_808
N = M + 27


def exponents(h, t, r):
    d_upper = h + t + 26 * r + 3
    main = M + 15 - d_upper
    error = 3_958_100 + ceil_div(d_upper, 2)
    return main, error


def physical():
    q = 67_108_859
    assert all(q % p for p in range(2, isqrt(q) + 1))
    assert 2**2599 < q**100 < 2**2600
    assert 3_957_806 + 27 + 19 + 28 + 52 + 1 < 3_958_000
    assert 2**23 * (2**26 + 1) ** 2 * (2**30 + 1) ** 2 < 16_259_998 * 2**112
    assert 87_000_000 * 694 + 1000 < 1000 * 2**26
    assert 4 * 87_000_000 > N
    assert 4 + 128 * 26 - 4096 + 14 < -740
    medium = ceil_div(N - 24_000_000, 26)
    assert medium - 12_000_000 + 14 < -146_000
    assert medium + 98_000_000 < 110_000_000
    tail = N - 196_000_000
    assert tail * 694 + 1000 < 1000 * 2**27
    edges = (98_000_000, 108_000_000, 110_000_000, 110_600_000, 110_732_000)
    for lower, upper in zip(edges, (*edges[1:], N - 2 * edges[-1])):
        moment = 3_957_807 + 2 + N - 2 * lower + 27 * (2**15 - 1)
        weighted = ceil_div(14 * (upper + 1) + moment, 15)
        print("lower, pair-count exponent before slack, weighted bound", lower, upper, weighted)
        assert weighted < 111_073_000
    for h, t, full in ((166_096_403, 43_000_000, 2), (160_096_403, 49_000_000, 462_000)):
        d_upper = h + t + 26 * full + 3
        new_error = 151 + max(ceil_div(d_upper, 2), ceil_div(M + 23 - 112_000_000, 2))
        full_main = M + 15 - d_upper
        assert new_error < 110_554_400
        assert full_main >= 111_084_417
        assert full_main + 14 - 24_000_000 > 87_000_000
        print("full main, new error", full_main, new_error)
        low, high = 0, full + 1
        while high - low > 1:
            mid = (low + high) // 2
            main, error = exponents(h, t, mid)
            if main - error >= 4100:
                low = mid
            else:
                high = mid
        for r in sorted({1, low, min(low + 1, full), full}):
            main, error = exponents(h, t, r)
            if r <= low:
                assert main > 113_000_001
                assert main + 14 - 24_000_000 > 89_000_000
            print("h, t, r, main, error, margin", h, t, r, main, error, main - error)


if __name__ == "__main__":
    physical()
    controls()
    complete_sums()
