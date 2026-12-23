"""Linear labels built from the square of the known prime M136279841."""
from hashlib import sha256
from math import isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_seven_record import RECORD
from grid_strip_holdout import small_primes

S = 59_633_129
SIZE = 1 << 26
CUTOFFS = (13, 32767, 1048575)
MASK_SHA = "4a1db2196712d78572166fa3b28afd626ee6f91173f62a8c0393870c154bc2ac"


def scaled_batch(p, s, count):
    """One common generator and a second shared residue for its fixed-point test."""
    order = (1 << p) - 1
    assert fmpz(order).is_prime()
    assert s >= 3 and s % 2 and ((3 * count - 1) << s) < order - 1
    stride = fmpz(order**2) << s
    values = [1 + (3*j + 2) * stride for j in range(count)]
    modulus = fmpz(1)
    for n in values:
        modulus = modulus.lcm(n)
    start = pow(fmpz(3), 1 << s, modulus)
    generator = pow(start, 1 << p, modulus) * pow(start, -1, modulus) % modulus
    image = pow(generator, 1 << p, modulus)
    primes = []
    for j, n in enumerate(values):
        w = pow(generator % n, 3*j + 2, n)
        y = pow(image % n, 3*j + 2, n)
        assert w == pow(fmpz(3), (n - 1) // order, n)
        assert y == pow(w, 1 << p, n) and w.gcd(n) == 1
        assert n % 24 == 17 and not n.is_perfect_power()
        prime = bool(n.is_prime())
        assert prime == (w != 1 and y == w)
        primes.append(prime)
    print("scaled p, s, labels, primes", p, s, count, sum(primes))
    return values, primes


def theta_checks(values, primes):
    """Independently enumerate the ordinary and primitive Gaussian coefficients."""
    step = int(values[1] - values[0])
    even = np.arange(2, isqrt(int(values[-1])) + 1, 2, dtype=np.int64)
    primitive = []
    ordinary = []
    for n in map(int, values):
        b = even[:isqrt(n)//2]
        squares = n - b**2
        a = np.sqrt(squares).astype(np.int64)
        indexes = np.flatnonzero(a**2 == squares)
        pairs = np.gcd(a[indexes], b[indexes])
        ordinary.append(len(pairs) % 2)
        primitive.append(int(np.count_nonzero(pairs == 1) % 2))
    assert primitive == primes
    assert [j for j in range(len(values)) if ordinary[j] != primitive[j]] == [26]
    assert values[26] == 11**2 * 354869321 and fmpz(354869321).is_prime()
    print("ordinary and primitive hits", sum(ordinary), sum(primitive))

    # For a residue a modulo h, the geometric denominator has step h*step.
    coefficients = {int(n): bit for n, bit in zip(values, primitive, strict=True)}
    probes = 0
    h = 1
    while h <= len(values):
        for a in range(h):
            last = int(values[a::h][-1])
            bit = sum(coefficients[n] for n in range(last, 0, -h * step)) % 2
            assert bit == sum(primes[a::h]) % 2
            probes += 1
        h *= 2
    print("dyadic subcolumn parities", probes)


def power_bounds():
    """Verify finite order cases at small B, with logarithms only at record scale."""
    p = RECORD
    assert p - 1 == 160 * 851749 and fmpz(851749).is_prime()
    factors = (3, 5, 5, 11, 17, 31, 41, 257, 65537, 61681, 414721,
               4278255361, 44479210368001)
    assert prod(factors) == 2**160 - 1 and all(fmpz(q).is_prime() for q in factors)
    low = 414721
    high = (2*p + 657) // 3
    assert 657 * low < 2*p - 2 and not any(low < q <= high for q in factors)
    remaining = [a for a in range(1 + 2*851749, high + 1, 2*851749)
                 if fmpz(a).is_prime() and pow(2, p - 1, a) == 1]
    assert remaining == [23848973, 74953913]
    for a, floor in zip(remaining, (2756, 12), strict=True):
        lower = arb(2)**(arb(2*p - 2) / a)
        upper = arb(2)**(arb(2*p + 657) / a)
        assert floor < lower < upper < floor + 1
        print("possible exponent and root interval", a, lower, upper)
    assert 3*p < 2**29 and 3*p//5 + 30 < p
    for z in range(9, 1025, 8):
        for a in range(3, 64, 2):
            delta = (z**a - 1) // (z - 1) - a
            first_term = a * (a - 1) // 2 * (z - 1)
            assert delta & -delta == first_term & -first_term
    assert 5 * (S + 29) < 332192810 < 2*p + S < 2*p + S + 28 < 7*S
    assert 100_000_000 * arb(10).log() < 332192810 * arb(2).log()


def screen():
    """Exclude record labels via small residues only. Hash the survivors in label order."""
    groups = [[] for _ in CUTOFFS]
    for q in small_primes(CUTOFFS[-1]):
        if q <= 3:
            continue
        stride = pow(2, S, q) * (pow(2, RECORD, q) - 1)**2 % q
        first = (-2 - pow(stride, -1, q)) * pow(3, -1, q) % q
        # Independently expand the three binary powers in the stride.
        expanded = pow(2, S + 2*RECORD, q) - pow(2, S + RECORD + 1, q) + pow(2, S, q)
        assert (1 + (3*first + 2) * expanded) % q == 0
        index = next(i for i, cutoff in enumerate(CUTOFFS) if q <= cutoff)
        groups[index].append((q, first))
    chunk = 1 << 23
    passed = [0] * len(CUTOFFS)
    digest = sha256()
    for start in range(0, SIZE, chunk):
        removed = bytearray(chunk)
        for i, group in enumerate(groups):
            for q, first in group:
                offset = (first - start) % q
                removed[offset::q] = bytes([1]) * ((chunk - 1 - offset) // q + 1)
            passed[i] += removed.count(0)
        digest.update(np.packbits(np.frombuffer(removed, np.uint8) == 0, bitorder="little"))
    assert passed == [38616088, 10868338, 8154009]
    assert digest.hexdigest() == MASK_SHA
    print("record survivors", passed, digest.hexdigest())
    bits = passed[-1] * 332192810 - (SIZE - 1) * 26
    print("shared modulus exceeds 2 to the power", bits)


if __name__ == "__main__":
    ctx.prec = 125
    ctx.threads = 1
    started = process_time()
    power_bounds()
    for case in ((5, 3, 1), (7, 3, 5), (13, 3, 64), (17, 7, 128),
                 (31, 9, 128), (61, 15, 128), (89, 35, 64)):
        values, primes = scaled_batch(*case)
        if case[0] == 13:
            theta_checks(values, primes)
    screen()
    print("CPU seconds", round(process_time() - started, 3))
