"""Check a shared 2-adic lattice scan against independent FLINT decisions."""
from collections import Counter
import json
from math import gcd, isqrt
from pathlib import Path

from flint import fmpz


def floor_sum(count, modulus, slope, offset):
    """Sum floor((slope*i + offset)/modulus) over 0 <= i < count."""
    result = 0
    while True:
        whole_slope, slope = divmod(slope, modulus)
        whole_offset, offset = divmod(offset, modulus)
        result += whole_slope * count * (count - 1) // 2 + whole_offset * count
        count, offset = divmod(slope * count + offset, modulus)
        if count == 0:
            return result
        slope, modulus = modulus, slope


def lattice_points(lo, hi, limit, modulus, slope, offset):
    """Report a congruence in a rectangle, skipping empty runs of columns."""
    def prefix(stop):
        # Columns lo,...,stop-1. Count lifts 0 <= v <= limit of each residue.
        first = offset + slope * lo
        n = stop - lo
        upper = floor_sum(n, modulus, -slope, limit - first)
        lower = floor_sum(n, modulus, -slope, -1 - first)
        return upper - lower

    total = prefix(hi + 1)
    seen = 0
    start = lo
    while seen < total:
        left, right = start, hi
        while left < right:
            mid = (left + right) // 2
            if prefix(mid + 1) > seen:
                right = mid
            else:
                left = mid + 1
        first = (slope * left + offset) % modulus
        for v in range(first, limit + 1, modulus):
            yield left, v
            seen += 1
        start = left + 1
    assert seen == total


def factor_pairs(m, first_k, length, stats):
    """Yield (index, smaller factor) once for each nontrivial coprime split."""
    if m < 4 or m % 2 or first_k < 1 or first_k % 6 != 5 or length < 1:
        raise ValueError("expected even m >= 4 and a nonempty block starting at 5 mod 6")
    q = 1 << m
    maximum = (first_k + 6 * (length - 1)) * q - 1
    root = isqrt(maximum)
    width = 1 << ((maximum.bit_length() + 2) // 3)
    if width * width > q or root >= q - 1:
        raise ValueError("need width² dividing 2^m and sqrt(maximum) below 2^m-1")
    stats["width"] = width
    for r in range(1, width, 2):
        s = (-pow(r, -1, width)) % width
        carry = (r * s + 1) // width
        slope = s * s % width
        offset = (s * carry) % width
        last_u = (root - r) // width
        # u=0 means a=r, so skip that column at r=1 (the trivial split).
        lo = 1 if r == 1 else 0
        while lo <= last_u:
            hi = min(last_u, 2 * lo - 1) if lo else 0
            least_a = r + width * lo
            limit = (maximum // least_a - s) // width
            stats["rectangles"] += 1
            for u, v in lattice_points(lo, hi, limit, width, slope, offset):
                a = r + width * u
                b = s + width * v
                stats["lattice_points"] += 1
                assert (a * b + 1) % (width * width) == 0
                k, rem = divmod(a * b + 1, q)
                if rem or b <= a:
                    continue
                j, step_rem = divmod(k - first_k, 6)
                if step_rem or not 0 <= j < length or gcd(a, b) != 1:
                    continue
                yield j, a
            lo = hi + 1


def control(m, h):
    first_k = (1 << h) + 1
    length = ((1 << h) + 4) // 6
    stats = Counter()
    parity = bytearray([255]) * ((length + 7) // 8)
    # Pair storage is for checking only. The parity scan needs just the bitmap.
    observed = set()
    for j, a in factor_pairs(m, first_k, length, stats):
        assert (j, a) not in observed
        observed.add((j, a))
        parity[j // 8] ^= 1 << (j % 8)

    expected = set()
    primes = repeated = 0
    for j in range(length):
        n = (first_k + 6 * j) * (1 << m) - 1
        prime = bool(fmpz(n).is_prime())
        assert bool(parity[j // 8] & (1 << (j % 8))) == prime
        primes += int(prime)
        factors = fmpz(n).factor()
        repeated += int(any(e > 1 for _, e in factors))
        # An independent coprime split puts each entire prime power on one side.
        divisors = [1]
        for p, e in factors:
            part = int(p) ** int(e)
            divisors += [part * previous for previous in divisors]
        expected.update((j, a) for a in divisors if 1 < a and a * a < n)
    assert observed == expected
    return dict(m=m, h=h, positions=length, primes=primes, repeated=repeated,
                nontrivial_pairs=len(observed), **stats)


def target():
    # Keep the large powers symbolic.
    m, first_k, length = 332_192_808, (1 << 30) + 1, 1 << 27
    last_k = first_k + 6 * (length - 1)
    bits = m + last_k.bit_length()
    exponent = (bits + 2) // 3
    root_exponent = (bits - 1) // 2
    assert 2 * exponent <= m and root_exponent < m - 1
    return dict(m=m, positions=length, maximum_bits=bits, width_exponent=exponent,
                odd_residues_exponent=exponent - 1,
                complete_dyadic_blocks_per_residue=root_exponent - exponent,
                bitmap_bytes=(length + 7) // 8)


if __name__ == "__main__":
    controls = [control(m, h) for m, h in ((16, 4), (22, 6), (24, 10), (26, 8))]
    result = dict(controls=controls, target=target())
    recorded = Path(__file__).with_name("result.json")
    if recorded.exists() and json.loads(recorded.read_text()) != result:
        raise ArithmeticError("lattice replay differs from the recorded results")
    print(json.dumps(result, indent=2))
