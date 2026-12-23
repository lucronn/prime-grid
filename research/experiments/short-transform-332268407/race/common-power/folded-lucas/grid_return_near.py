"""Exact prime read as a return in a cyclic polynomial, and limits on earlier traces."""

from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import gcd, lcm, prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz, nmod_poly

from grid_return_blocks import decode, weight
from grid_return_control import DIGEST, SCREEN, SURVIVORS
from grid_return_supply import H, M, make_grid, primes_through


def full_size():
    rows, cols = make_grid()
    data = SCREEN.read_bytes()
    assert sha256(data).hexdigest() == DIGEST
    assert int.from_bytes(data, "little").bit_count() == SURVIVORS
    smallest = []
    for i, a in enumerate(rows):
        row = int.from_bytes(data[1024 * i:1024 * (i + 1)], "little")
        if row:
            smallest.append(a * cols[(row & -row).bit_length() - 1])
    assert min(smallest) == 7
    u = H // 27
    assert u * 27 == H and u % 3 and all(u % d == 0 for d in rows + cols)
    assert gcd(rows[-1], cols[-1]) == 1
    log2, log3 = arb(2).log(), arb(3).log()
    bound = (M * log2 - 2 * arb(u).log()) / log3
    t = int(bound.floor().unique_fmpz())
    rank_bits = (t * log3 - arb(SURVIVORS).log()) / log2
    half = (M * log2 + arb(7).log()) / (2 * log3)
    assert 209589879 < bound < 209589880 and rank_bits > 332192075
    assert 104795164 < half < 104795165 and half < t
    print("Lower bound on log2 recurrence order at largest t", t, rank_bits)
    print("Mixed degree power of three", half.floor())


def cyclic():
    # Use a dense cyclic polynomial power over Z/(3^25) for all examples.
    for pair, e, expected in [((17, 113), 56, (7, 7)), ((17, 209), 8, (8, 7)),
                              ((17, 65), 8, (7, 6)), ((65, 209), 8, (8, 5))]:
        length = lcm(*pair)
        modulus = 3**25
        unit = nmod_poly([0], modulus)
        for n in pair:
            unit[length // n] = 1
        cycle = nmod_poly([-1] + [0] * (length - 1) + [1], modulus)
        result = unit.pow_mod(3**e, cycle)
        values = [int(result[length - length // n]) for n in pair]
        truth = [int(pow(3, e, n) == n - 1) for n in pair]
        assert truth == [int(fmpz(n).is_prime()) for n in pair]
        valuations = [next(i for i in range(25) if (v - y) % 3**(i + 1))
                      for v, y in zip(values, truth)]
        assert tuple(valuations) == expected
        print("Cyclic powers, labels, e, matching trits", pair, e, valuations)


def mixed_degree():
    # Both signs are actual powers. The second fixes the composite mod 16385.
    p, n = 114689, 16385
    m, u, t = 14, 7, 3
    k = 3**t
    e = u << (m - 1)
    assert k * u**2 < 1 << m and k**2 < p
    assert fmpz(p).is_prime() and n == 5 * 29 * 113
    period = lcm(4, 28, 112)
    shift = lcm(period, e)
    assert (shift // e) % 2
    length = lcm(n, p)
    b = pow(3, e - t, length)
    other = pow(3, e - t + shift, length)
    assert (b - other) % n == 0 and (b + other) % p == 0 and (b * k + 1) % p == 0
    degree = k + 1
    tested, differences = 0, []
    for a in range(-degree, degree + 1):
        r = degree - abs(a)
        for c in range(-r, r + 1):
            s = r - abs(c)
            for d in range(-s, s + 1):
                radius = s - abs(d)
                for f in range(-radius, radius + 1):
                    first = a * (length // p) + c * (length // n)
                    second = d * (length // p) + f * (length // n)
                    left = (first + b * second) % length == 0
                    right = (first + other * second) % length == 0
                    if left != right:
                        differences.append((a, c, d, f))
                    tested += 1
    assert set(differences) == {(a, 0, d, 0) for a in (-1, 1) for d in (-k, k)}
    print("Signed mixed monomials up to degree", degree, tested, "differences", differences)


def direct_walk(labels, e, t):
    # Enumerate the supports of all monomials and keep exactly the returns.
    length = lcm(*labels)
    targets = {length - length // n: i for i, n in enumerate(labels)}
    b = pow(3, e - t, length)
    jumps = [b * (length // n) % length for n in labels]
    word = 0
    for path in combinations_with_replacement(jumps, 3**t):
        index = targets.get(sum(path) % length)
        if index is not None:
            # Only constant paths return, with multinomial coefficient 1.
            assert all(step == jumps[index] for step in path)
            word += weight(index)
    return word


def small_grid():
    m, h = 110, 2**36 - 1
    u = h // 27
    base = prod(primes_through(65536))
    blocks = (5, 7, 13, 19, 37, 73, 109)
    assert u == prod(blocks) and 9 * u**2 < 1 << m
    labels = sorted(1 + (d << m) for factors in product(*[(1, p) for p in blocks])
                    if (d := prod(factors)) % 3 == 1 and gcd(1 + (d << m), base) == 1)
    truth = [i for i, n in enumerate(labels) if fmpz(n).is_prime()]
    assert len(labels) == 11 and truth == [1, 2, 3, 8]
    e = h << (m - 1)
    for offset in (e // 2, e, 2 * e):
        value = direct_walk(labels, offset, 2)
        assert decode(value) == ((4, truth) if e == offset else (0, []))
        print("Nine-step return at e ratio times two and word", 2 * offset // e, value)

    def direct():
        return [i for i, n in enumerate(labels) if pow(3, (n - 1) // 2, n) == n - 1]

    def walk():
        return decode(direct_walk(labels, e, 1))[1]

    timings = {walk: [], direct: []}
    for run in range(8):
        for method in (reversed(timings) if run % 2 else timings):
            start = process_time()
            for _ in range(10):
                assert method() == truth
            timings[method].append((process_time() - start) / 10)
    a, b = median(timings[walk]), median(timings[direct])
    print("Three-step walk and separate Proth CPU seconds, ratio", a, b, a / b)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    ctx.prec = 120
    ctx.threads = 1
    full_size()
    cyclic()
    mixed_degree()
    small_grid()
