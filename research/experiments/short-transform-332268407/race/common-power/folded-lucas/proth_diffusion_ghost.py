"""Binary nome expansion, logarithmic coefficients and disjoint leading terms."""

from collections import Counter
from functools import cache
from math import comb, isqrt
from time import process_time

from flint import ctx, fmpz, nmod_poly

from proth_diffusion_cartier import monomials, multiply
from proth_diffusion_slope import direct, known_point
from proth_eta import EXPONENT
from proth_eta_paths import path_series, substitute


def valuation(n):
    assert n
    return (n & -n).bit_length() - 1


def units(bits):
    """Compute b_n / 8^popcount(n) mod 2^bits by the Landen substitution."""
    mask = (1 << bits) - 1

    @cache
    def value(n):
        if n == 0:
            return 1
        total = 0
        for i in range(n % 2, min(n + 1, max(12, bits)), 2):
            shift = 2 * i + 3 * ((n - i).bit_count() - n.bit_count())
            if shift >= bits:
                continue
            coefficient = comb(2 * n, i)
            if shift < 0:
                assert coefficient % (1 << -shift) == 0
                coefficient >>= -shift
            else:
                coefficient <<= shift
            if coefficient & mask:
                total += coefficient * value((n - i) // 2)
        return total & mask

    def limit(d):
        steps = (bits + 2) // 5
        return value(d << steps)

    return value, limit


def direct_check():
    size = 256
    modulus = 1 << 60
    even = nmod_poly([1] + [2 * int(isqrt(i)**2 == i) for i in range(1, size)], modulus)
    odd = nmod_poly([int(isqrt(4 * i + 1)**2 == 4 * i + 1) for i in range(size)], modulus)
    ratio = (even * odd.inverse_series_trunc(size)).pow_trunc(4, size)
    value, _ = units(14)
    for n in range(1, size):
        b = int(ratio.pow_trunc(n, n + 1)[n])
        shift = 3 * n.bit_count()
        assert valuation(b) == shift
        assert (b >> shift) % (1 << 14) == value(n)
    gaps = 0
    for n in range(1, 4096):
        positions = list(monomials(n))
        for i, j in zip(positions, positions[1:]):
            lo = n % (1 << j)
            delta = value(n) - value(lo) * value(n - lo)
            assert valuation(delta) == j - i
            gaps += 1
    print("Direct logarithmic coefficients, separated digit checks", size - 1, gaps)
    lifted, _ = units(96)
    for odd in range(1, 64, 2):
        for t in range(16):
            m = odd << t
            assert valuation(lifted(2 * m) - lifted(m)) == 5 * t + 2
    prime_index, composite_index = 1 + (29 << 93), 1 + (116 << 93)
    assert valuation(lifted(prime_index) - lifted(composite_index)) == 93
    divisors = (6_180_539, 34_281_866_387, 5_421_965_836_961)
    assert all(fmpz(p).is_prime() for p in divisors)
    assert divisors[0] * divisors[1] * divisors[2] == composite_index
    assert (1 + 116 * pow(2, EXPONENT, 31)) % 31 == 0
    print("Dyadic checks, common low bits on the prime and composite", 512, 93)


def binary_ah(size):
    """Artin-Hasse coefficients via the integral Euler product in characteristic two."""
    mask = (1 << size) - 1
    modulus = 1 << size.bit_length()
    result = 1
    for d in range(1, size, 2):
        exponent = -int(fmpz(d).moebius_mu()) * pow(d, -1, modulus) % modulus
        for bit in monomials(exponent):
            if d << bit < size:
                result = (result ^ (result << (d << bit))) & mask
    return result


def factor(d, size, limit, ah):
    """Use units scaled by 8^popcount, after removing the leading power of eight."""
    modulus = 1 << size.bit_length()
    exponent = -limit(d) * pow(d, -1, modulus) % modulus
    assert exponent % 2 == 1
    result = 1
    for bit in monomials(exponent):
        step = d << bit
        if step >= size:
            break
        atom = sum(1 << (i * step) for i in ah if i * step < size)
        result = multiply(result, atom, size)
    return result


def expand(size):
    """Reconstruct A(t) by odd indices without using its theta-path coefficients."""
    _, limit = units(size.bit_length())
    ah = list(monomials(binary_ah(size)))
    result = 1
    factors = 0
    for d in range(1, size, 2):
        scale = 8 ** (d.bit_count() - 1)
        if d * scale >= size:
            continue
        factors += 1
        reduced = factor(d, (size + scale - 1) // scale, limit, ah)
        expanded = sum(1 << (i * scale) for i in monomials(reduced))
        result = multiply(result, expanded, size)
    return result, factors


def weighted(a, size):
    result = 0
    shift = 2
    while shift < size:
        result ^= a << shift
        shift *= 4
    return result % (1 << size)


def compare():
    for size in (128, 512, 2048, 8192):
        start = process_time()
        a, factors = expand(size)
        elapsed = process_time() - start
        assert substitute(a, size) == sum(1 << (i * (i + 1) // 2)
                                          for i in range(isqrt(2 * size) + 1)
                                          if i * (i + 1) // 2 < size)
        if size <= 512:
            assert a == path_series(size)
        print("Precision, active factors, expansion CPU seconds",
              size, factors, round(elapsed, 5))
    assert weighted(a, 25) & sum(1 << i for i in range(0, 25, 8)) == 1 << 24
    series = weighted(a, size)
    checked = ones = 0
    for m in range(5, 16, 2):
        step = 1 << (m - 3)
        height = size // step
        section = sum(((series >> (step * u)) & 1) << u for u in range(height))
        coefficients = substitute(section, height)
        for h in range(2, height, 3):
            raw = len(direct(1 + (h << m))) % 2
            assert (coefficients >> h) & 1 == raw
            ones += raw
            checked += 1
    print("Circle comparisons, set bits", checked, ones)


def pair_histogram(p, d):
    """Count B subset of p-d by weight of p+2+3B, with a prescribed low nibble."""
    available = (p - d) & ~1
    states = {(p + 2, 0): 1}
    for i in range(max(4, available.bit_length())):
        new = Counter()
        for (carry, weight), count in states.items():
            for digit in range(1 + ((available >> i) & 1)):
                value = carry + 3 * digit
                new[value >> 1, weight + value % 2] += count
        states = new
        if i == 3:
            states = {(carry, weight): count for (carry, weight), count in states.items()
                      if 4 - weight == d}
    result = Counter()
    for (carry, weight), count in states.items():
        result[weight + carry.bit_count()] += count
    return result


def leading_counts(depth, maximum_weight):
    """First nonconstant terms of two- and three-bit indices, disjoint high bits."""
    width = (3 + 4 * (depth + maximum_weight)).bit_length()
    assert width < depth
    counts = [0] * (maximum_weight + 1)
    for p in range(max(1, depth - width), depth + maximum_weight + 1):
        if p % 2 == 0:
            continue
        for d in range(min(p, 3) + 1):
            for weight, count in pair_histogram(p, d).items():
                key = p - depth + weight
                if 0 <= key <= maximum_weight:
                    counts[key] += count
    return counts


def brute(depth, u):
    target = u << depth
    count = 0
    for pairs in range(target.bit_length() // 2 + 1):
        for singles in range(target.bit_length() + 1 - 2 * pairs):
            rest = target - 3 - singles - 8 * pairs
            if rest <= 0 or rest % 2 or rest.bit_count() != singles + 2 * pairs:
                continue
            slots = (rest >> 4).bit_count()
            count += comb(slots, 2 * pairs) % 2
    return count


def leading_checks():
    tests = 0
    for depth in (12, 17, 30, 44, 87):
        counts = leading_counts(depth, 6)
        for u in range(1, 65):
            assert counts[(u - 1).bit_count()] == brute(depth, u)
            tests += 1
    print("Direct block totals checked", tests)
    assert known_point(93, 29) == (525975762176665, 102720916647412)
    for exponent in (93, EXPONENT):
        depth = exponent - 6
        start = process_time()
        counts = leading_counts(depth, 27)
        elapsed = process_time() - start
        partial = sum((counts[(u - 1).bit_count()] % 2) << u for u in range(1, 30))
        first = (substitute(partial, 30) >> 29) & 1
        print("Exponent, first-label bit, odd classes, CPU seconds",
              exponent, first, [w for w, n in enumerate(counts) if n % 2], round(elapsed, 5))
        print("Counts", counts)
        if exponent == EXPONENT:
            assert all(n % 2 == 0 for n in counts)
        else:
            assert first == 0


def tagged_rank():
    """Check exact dimensions of the two tagged families before pairing."""
    _, limit = units(8)
    ah = list(monomials(binary_ah(128)))
    base = weighted(factor(1, 128, limit, ah), 128)
    v = sum(1 << (i // 8 - 3) for i in monomials(base) if i % 8 == 0)
    prefixes = []
    for w in range(4):
        column = v
        for bit in monomials(w):
            atom = factor(1 + (2 << bit), 12, limit, ah) ^ 1
            column = multiply(column, atom, 12)
        prefixes.append(list(monomials(column & 4095)))
    for d, w in enumerate((0, 1, 0, 0, 0, 1, 3, 2, 2), start=3):
        assert min(i for i in prefixes[w] if (i - d) % 8 == 0) == d
        assert min(prefixes[w]) + 9 > d
    rows = [1]
    for d in range(1, 34, 2):
        if d.bit_count() == 3:
            atom = factor(d, 34, limit, ah) ^ 1
            rows += [multiply(row, atom, 34) for row in rows]
    unique = set(rows) - {0}
    assert len(unique) == len({valuation(row) for row in unique}) == 15
    print("Column prefixes, pair rows below 34", prefixes, len(unique))
    reachable = 1
    for i in range(2, 6):
        for j in range(1, i):
            reachable |= reachable << (1 + (1 << i) + (1 << j))
    assert all((reachable >> v) & 1 for v in range(34, 225))
    assert 1 + 64 + 32 <= 225 - 34
    print("Exact tagged rank is 29 times 2^", EXPONENT - 9, "minus 19")


def scaled_rank():
    """Compute the entire on/off matrix at m=10 by direct binary multiplication."""
    height = 29
    stride = 2
    last = height * stride
    precision = 64 * last + 1
    _, limit = units(precision.bit_length())
    ah = list(monomials(binary_ah(precision)))
    base = weighted(factor(1, precision, limit, ah), precision)
    columns = [sum(1 << (i // 8) for i in monomials(base) if i % 8 == 0)]
    rows = [1]
    for weight, family, size in ((2, columns, 8 * last + 1), (3, rows, last + 1)):
        for d in range(1, size, 2):
            if d.bit_count() == weight:
                atom = factor(d, size, limit, ah)
                family += [multiply(item, atom, size) for item in family]
    columns = [sum(1 << (i // 8) for i in monomials(c) if i % 8 == 0) for c in columns]
    mask = sum(((substitute(1 << u, height + 1) >> height) & 1) << (u * stride)
               for u in range(height + 1))
    pivots = {}
    for row in rows:
        functional = 0
        for i in monomials(row):
            functional ^= mask >> i
        vector = sum(((functional & c).bit_count() % 2) << j for j, c in enumerate(columns))
        while vector:
            pivot = vector.bit_length()
            if pivot not in pivots:
                pivots[pivot] = vector
                break
            vector ^= pivots[pivot]
    assert len(pivots) == last - 19
    print("Scaled matrix dimensions and exact rank", len(rows), len(columns), len(pivots))


def prize():
    lower, upper, scale = 13802, 13803, 10000
    assert lower**4 < lower**3 * scale + scale**4
    assert upper**4 > upper**3 * scale + scale**4
    assert lower**1000 > scale**1000 << 464
    assert upper**1000 < scale**1000 << 465
    depth = EXPONENT - 3
    print("Log2 bounds on number of active factors",
          (depth - 4) // 1000 * 464, ((depth + 4) // 1000 + 1) * 465)
    value, limit = units(48)
    g = value(1) * limit(29) % (1 << 48)
    print("48-bit normalized b_n, normalized b_29 limit, states",
          g, limit(29), value.cache_info().currsize)


if __name__ == "__main__":
    start = process_time()
    ctx.threads = 1
    direct_check()
    compare()
    leading_checks()
    tagged_rank()
    scaled_rank()
    prize()
    print("CPU seconds", round(process_time() - start, 4))
