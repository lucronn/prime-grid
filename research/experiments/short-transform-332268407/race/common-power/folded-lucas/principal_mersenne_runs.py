"""Check the dyadic square counts, the cyclic computation, and the exact CRT law."""

from collections import Counter
from math import gcd, prod
from time import process_time

from flint import fmpz
import numpy as np

from principal_triangular import lucas
from principal_window import prime_table


def precision(p):
    return (6*p+42+28)//29


def expected(n, u, s):
    symbol = fmpz(u).jacobi(n)
    assert symbol
    return ((1 << s)-2) if symbol < 0 else 0


def factors(n):
    result = [(int(q), e) for q, e in fmpz(n).factor()]
    assert prod(q**e for q, e in result) == n
    assert all(fmpz(q).is_prime() for q, _ in result)
    return result


def word(q, e, s):
    """Column for a nonsquare multiplier at just this prime."""
    mask = (1 << s)-1
    power, total = 1, 0
    for _ in range(e):
        power = power*q & mask
        total ^= power
    return total & ~1


def from_factors(parts, u, s):
    total = 0
    for q, e in parts:
        if fmpz(u).jacobi(q) < 0:
            total ^= word(q, e, s)
    return total


def direct(n, u, s):
    """Literal half-range count, bounded to small controls."""
    assert n < 1 << 25
    result = 0
    for first in range(1, n//2+1, 1 << 16):
        x = np.arange(first, min(n//2+1, first+(1 << 16)), dtype=np.uint64)
        y = x*x % n
        z = y*u % n
        for j in range(1, s):
            # The two zero counts cancel for a unit u.
            total = np.count_nonzero(y <= (n >> j)) + np.count_nonzero(z <= (n >> j))
            result ^= (int(total) & 1) << j
    return result


def representatives(p):
    """Generate binary necklaces. Odd weight picks one from each complement pair."""
    assert p % 2 == 1
    bits = [0]*(p+1)

    def generate(pos, period, code):
        if pos > p:
            if p % period == 0 and period > 1 and code.bit_count() % 2:
                yield code
            return
        bit = bits[pos-period]
        bits[pos] = bit
        yield from generate(pos+1, period, 2*code+bit)
        if not bit:
            bits[pos] = 1
            yield from generate(pos+1, pos, 2*code+1)

    yield from generate(1, 1, 0)


def zero_blocks(values, p, s):
    """Count all cyclic starts using one XOR reduction per block length."""
    n = (1 << p)-1
    zeros = n ^ values
    starts = zeros
    total = 0
    for j in range(1, s):
        total |= (int(np.bitwise_xor.reduce(starts)).bit_count() & 1) << j
        rotated = (starts >> 1) | ((starts & 1) << (p-1))
        starts = zeros & rotated
    return total


def runs(value, p):
    """Independent check by counting actual maximal zero runs in the cyclic word."""
    if value == 0:
        return 0
    binary = format(value, f"0{p}b")
    start = binary.index("1")
    result = 0
    for gap in (binary[start:]+binary[:start]).split("1"):
        if gap:
            result ^= 1 << len(gap)
    return result


def quarter_bit(d, j):
    """Parity with leading 11 and bit j set in the expansion of k/d for 0 < k < d."""
    count = d//4+1
    slope = pow(2, j+1, 2*d)
    offset = 0
    modulus = d
    total = d//4
    while True:
        whole, slope = divmod(slope, modulus)
        extra, offset = divmod(offset, modulus)
        total += whole*count*(count-1)//2 + extra*count
        height = slope*count+offset
        if height < modulus:
            return total & 1
        count, offset = divmod(height, modulus)
        modulus, slope = slope, modulus


def triples(values, p):
    """All parities of cyclic triples (0,1,j), in parallel over representatives."""
    mask = (1 << p)-1
    adjacent = values & ((values << 1) | (values >> (p-1)))
    word = 0
    for j in range(2, p):
        shifted = ((values << j) & mask) | (values >> (p-j))
        word |= (int(np.bitwise_xor.reduce(adjacent & shifted)).bit_count() & 1) << j
    return word


def triple_formula(parts, u, p):
    total = 0
    for q, e in parts:
        if fmpz(u).jacobi(q) < 0:
            for a in range(1, e+1):
                total ^= sum(quarter_bit(q**a, j) << j for j in range(2, p))
    return total


def measured(p, units):
    n = (1 << p)-1
    start = process_time()
    reps = np.fromiter(representatives(p), dtype=np.uint64)
    if fmpz(p).is_prime():
        assert len(reps)*2*p == n-1
    squared = reps*reps % n
    common = zero_blocks(squared, p, p)
    triple_base = triples(squared, p)
    init = process_time()
    parts = factors(n)
    tested = 0
    for u in units:
        assert gcd(n, u) == 1
        values = squared*u % n
        actual = common ^ zero_blocks(values, p, p)
        assert actual == from_factors(parts, u, p)
        triple_word = triple_base ^ triples(values, p)
        assert triple_word == triple_formula(parts, u, p)
        if fmpz(n).is_prime():
            target = (expected(n, u, p) & ~3) if p > 3 else 0
            assert triple_word == target
        if p <= 17 or u == units[0]:
            maximal = 0
            for y, z in zip(squared, values):
                maximal ^= runs(int(y), p) ^ runs(int(z), p)
            mask = (1 << (p-2))-2
            assert (maximal & mask) == ((actual ^ (actual >> 2)) & mask)
        tested += 1
    compared = process_time()
    for u in units:
        assert direct(n, u, p) == from_factors(parts, u, p)
    finished = process_time()
    print("p, necklaces, units, CPU s init / comparisons incl runs / direct", p, len(reps),
          tested, *(round(t, 5) for t in (init-start, compared-init, finished-compared)))
    return tested


def rank(columns):
    pivots = {}
    for value in columns:
        while value:
            j = value.bit_length()
            if j not in pivots:
                pivots[j] = value
                break
            value ^= pivots[j]
    return len(pivots)


def exact_probabilities():
    distribution = Counter()
    prime_count = 0
    for p in prime_table(127):
        if p < 23:
            continue
        n = (1 << p)-1
        parts = factors(n)
        s = precision(p)
        mask = (1 << s)-2
        columns = [word(q, e, s) ^ (mask if e % 2 else 0) for q, e in parts]
        dim = rank(columns)
        passing = sum(not sum_bits for sum_bits in all_sums(columns))
        assert passing == 1 << (len(parts)-dim)
        assert (dim == 0) == lucas(p)
        if dim == 0:
            prime_count += 1
        else:
            distribution[dim] += 1
        if p in (23, 43, 113):
            print("p, s, discrepancy columns, rank", p, s, columns, dim)
    print("prime controls, composite ranks", prime_count, sorted(distribution.items()))
    assert 7_499_997 * 2**64 < 2**87
    assert 7_499_997 * 2**64 * 3**210 < 4**210
    print("precision, largest required maximal run", precision(500_000_000),
          precision(500_000_000)-3)


def all_sums(columns):
    words = [0]
    for column in columns:
        words += [value ^ column for value in words]
    return words


def general_controls():
    """The CRT formula also holds for repetitions and products outside the target family."""
    tests = 0
    for n in (7**2, 7**3, 7**4, 17**2, 7**2*17, 23*89, 31*127*7, 7*7*73*127):
        parts = factors(n)
        for u in (2, 3, 5, 11, 13, n-1):
            if gcd(n, u) != 1:
                continue
            assert direct(n, u, n.bit_length()) == from_factors(parts, u, n.bit_length())
            tests += 1
    # One CRT count on a product equals the XOR of the local words.
    left, right = 2**5-1, 2**11-1
    for u in (2, 3, 5, 7, 11):
        assert direct(left*right, u, 5) == (direct(left, u, 5) ^ direct(right, u, 5))
    for d in range(3, 200, 2):
        for j in range(2, 18):
            count = sum(((1 << (j+1))*k//d) & 1 for k in range(3*d//4+1, d))
            assert count % 2 == quarter_bit(d, j)
    print("extra controls, product controls, floor sums", tests, 5, 99*16)


def timing():
    p = 23
    n = (1 << p)-1
    s = precision(p)
    first = process_time()
    reps = np.fromiter(representatives(p), dtype=np.uint64)
    y = reps*reps % n
    common = zero_blocks(y, p, s)
    built = process_time()
    units = [u for u in range(3, 36, 2) if gcd(n, u) == 1]
    words = [common ^ zero_blocks(y*u % n, p, s) for u in units]
    elapsed = process_time()-built
    start_direct = process_time()
    checks = [direct(n, u, s) for u in units]
    direct_time = process_time()-start_direct
    assert checks == words
    start_lucas = process_time()
    for _ in range(1000):
        assert not lucas(p)
    lucas_time = (process_time()-start_lucas)/1000
    print("p=23 setup, filtered, all direct, one LL CPU s", round(built-first, 6),
          round(elapsed, 6), round(direct_time, 6), round(lucas_time, 9))
    print("p=23 units tested and rejected", len(units),
          sum(w != expected(n, u, s) for w, u in zip(words, units)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    general_controls()
    count = 0
    for exponent in (3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23):
        modulus = (1 << exponent)-1
        candidates = (3, 5, 7, 11, 13, modulus-1) if exponent <= 17 else (3, modulus-1)
        count += measured(exponent, [u for u in candidates if gcd(modulus, u) == 1])
    print("necklace comparisons", count)
    exact_probabilities()
    timing()
