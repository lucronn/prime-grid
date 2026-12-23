"""The first informative eta bit, its square layers and mixed-radix readers."""

from math import factorial, isqrt, prod
from statistics import median
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, fmpz_poly

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B, prime_range
from grid_parallel_sqjointcm import euler


def bounds():
    p, ell = 1_099_511_627_953, 2**61 - 1
    assert fmpz(p).is_prime() and p % 120 == 73 and 2**40 < p < 2**41
    assert fmpz(ell).is_prime() and ell % 24 != 1 and ell != p
    assert 28**256 * 2**41 < factorial(256)
    assert 8 + 40 * 255 + 41 < 11_000
    bits = A - 3 + (B - 1) * arb(3).log() / arb(2).log()
    assert bits > 332_192_808
    print("Minimum log2 index", bits)
    for cut, depth in ((83_048_203, 453_700), (166_000_000, 465)):
        radix_bits = 122 * depth + 3
        modulus_bits = 5 + cut + 2 + radix_bits + 2
        period_bits = modulus_bits + 3 + 41 + 61 * depth
        norm_bits = 41 + 2 * (period_bits + 11_001)
        # The entire row fits, including the largest low digit block.
        assert modulus_bits < norm_bits and norm_bits + 1 < bits
        # Bernoulli's inequality gives (1 - 2^-61)^depth > 1/2.
        assert depth < 2**60
        print(
            "Cut, depth, norm bits, log2 rank above",
            cut,
            depth,
            norm_bits,
            61 * depth - 1,
        )


def prefix():
    size = 2**16
    base = euler(1, 4 * size)
    pair = base.mul_low(base, 4 * size)
    fourth = pair.mul_low(pair, 4 * size)
    squares = [0] * size
    for y in range(1, isqrt((size - 1) // 2) + 1):
        squares[2 * y * y] = 1
    mixed = base.mul_low(fmpz_poly(squares), size)
    # Group odd squares in successive Frobenius powers of Jacobi's product.
    jacobi = pair.mul_low(base, size)
    layered = [0] * size
    step = 2
    while step < size:
        for j, index in enumerate(range(step, size, 8 * step)):
            layered[index] ^= int(jacobi[j]) % 2
        step *= 4
    assert squares == layered
    # Count unordered proper divisor pairs by toggling all d times integers > d.
    parity = np.zeros(24 * size, dtype=bool)
    for d in range(1, isqrt(len(parity)) + 1):
        parity[d * (d + 1) :: d] ^= True
    nonsquare = hits = 0
    for v in range(size):
        n = 24 * v + 1
        bit = int(mixed[v]) % 2
        assert (int(fourth[4 * v]) - int(base[v])) % 4 == 2 * bit
        if isqrt(n) ** 2 != n:
            assert not base[v] and bit == parity[n]
            nonsquare += 1
            hits += bit
    print("Indices, nonsquares, marked nonsquares", size, nonsquare, hits)


def grid_tails():
    """For each row or column, certify the entire run beyond its crossing."""
    log3 = arb(3).log() / arb(2).log()
    primes = list(prime_range(5, 74))
    binary = []
    ternary = []
    witnesses = []
    for j in range(SIDE):
        b = B + 4 * j
        cut = (b * log3 - A) / 4
        i = int(cut.floor().unique_fmpz()) + 1
        assert 0 < i and i - 1 < cut < i
        if i >= SIDE:
            continue
        binary.append(SIDE - i)
        a = A + 4 * i
        if b * log3 < a - 2:
            continue
        assert a - 2 < b * log3 < a
        for p in primes:
            # A square solution m would give (3m)^2 = 3(U + 1 - T/4).
            test = 3 * (pow(3, b, p) + 1 - pow(2, a - 2, p))
            if pow(test, (p - 1) // 2, p) == p - 1:
                witnesses.append(p)
                break
        else:
            raise AssertionError((i, j, "No nonsquare witness"))
    for i in range(SIDE):
        a = A + 4 * i
        cut = (a / log3 - B) / 4
        j = int(cut.floor().unique_fmpz()) + 1
        assert j - 1 < cut < j and 0 <= j < SIDE
        ternary.append(SIDE - j)
    assert sum(binary) + sum(ternary) == SIDE**2
    assert A // 2 - 2 == 83_048_201 and (B // 2) * log3 > 83_048_201
    assert (len(witnesses), max(witnesses)) == (2582, 73)
    print("Close binary cases, largest witness", len(witnesses), max(witnesses))
    for name, runs in (("binary", binary), ("ternary", ternary)):
        layers = sum(length * (length + 1) // 2 for length in runs)
        print(
            name,
            "labels, layers, longest tail through endpoint",
            sum(runs),
            layers,
            max(runs),
        )


def norm_pairs(n):
    for y in range(1, isqrt((n - 1) // 48) + 1):
        residual = n - 48 * y * y
        x = isqrt(residual)
        if x * x == residual:
            yield x, y


def fifth_base(n):
    z = pow(5, (n - 1) // 6, n)
    return (z * z - z + 1) % n == 0


def smooth():
    labels, false_hits = [], []
    binary = ternary = primes = 0
    for a in range(6, 31, 4):
        for b in range(5, 22, 4):
            n = 1 + (3**b << a)
            if n.bit_length() > 39:
                continue
            labels.append(n)
            pairs = list(norm_pairs(n))
            endpoint = (1, 2 ** (a // 2 - 2) * 3 ** (b // 2))
            t, u = 2**a, 3**b
            if t > u:
                binary += 1
                depth = 0
                while 16 ** (depth + 1) * u < t:
                    depth += 1
                power = 2 ** (a // 2 - 2 - depth)
            else:
                ternary += 1
                depth = 0
                while 81 ** (depth + 1) * t < u:
                    depth += 1
                power = 3 ** (b // 2 - depth)
            layer = [pair for pair in pairs if pair[1] % power == 0]
            assert layer == [endpoint]
            prime = bool(fmpz(n).is_prime())
            assert (len(pairs) == 1) == prime == fifth_base(n)
            primes += prime
            if len(pairs) % 2 and not prime:
                false_hits.append((a, b, n, len(pairs)))
    assert false_hits == [(10, 13, 7**2 * 33_318_097, 3)]
    print(
        "Smooth labels, binary/ternary endpoints, primes, false hits",
        len(labels),
        binary,
        ternary,
        primes,
        false_hits,
    )
    for name, test, repeats in (
        ("norm parity", lambda n: sum(1 for _ in norm_pairs(n)) % 2, 3),
        ("base five", fifth_base, 31),
    ):
        times = []
        for _ in range(repeats):
            start = process_time()
            hits = sum(map(test, labels))
            times.append(process_time() - start)
        assert hits == primes + (name == "norm parity")
        print(name, "CPU microseconds per batch", round(median(times) * 1e6, 2))


def identity(depth):
    h, p, ell = 3, 73, 7
    radix = 256 if depth == 1 else 16384
    modulus = 24 * h * radix
    columns = [0]
    for i in range(depth):
        columns = [j + 5 * c * ell ** (2 * i + 1) for j in columns for c in range(ell)]
    assert max(columns) < radix
    roots = {u * u % modulus: u for u in range(1, modulus, 2)}
    scale = pow(p * ell ** (2 * depth), -1, modulus)
    for diagonal in columns:
        target = (1 + 24 * h * diagonal) * scale % modulus
        root = roots[target]
        for v in range(root, root + 10 * modulus, modulus):
            u = ell**depth * v
            if u % p and u % 5 in (1, 4):
                break
        else:
            raise AssertionError("Missing root in the reduced progression")
        row, remainder = divmod(p * u * u - 1, modulus)
        assert remainder == 24 * h * diagonal
        for j in columns:
            n = 1 + 24 * h * (j + radix * row)
            assert n % 120 == 73 and isqrt(n) ** 2 != n
            tau = prod(int(e) + 1 for _, e in fmpz(n).factor())
            assert (tau % 4 == 2) == (j == diagonal)
            if depth == 1:
                assert sum(1 for _ in norm_pairs(n)) % 2 == (j == diagonal)
    print(
        "Identity order, entries, direct norm checks",
        len(columns),
        len(columns) ** 2,
        len(columns) ** 2 if depth == 1 else 0,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 128
    ctx.threads = 1
    start = process_time()
    bounds()
    prefix()
    grid_tails()
    smooth()
    identity(1)
    identity(2)
    print("CPU seconds", process_time() - start)
