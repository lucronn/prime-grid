"""Three short cancellations per square for the two-term binary prime candidates."""

from statistics import median
from time import process_time

import gmpy2 as gmp
from flint import ctx, fmpz, fmpz_mpoly_ctx

from grid_parallel_pellbinary import SIZE, S, sparse_depth


def identities():
    """Check both eliminations as exact polynomial identities."""
    u, j, U, V, F = fmpz_mpoly_ctx.get(("u", "j", "U", "V", "F")).gens()
    v = V + j * F - u
    k = j * u - U
    residual = u * v - U * F + j
    assert (1 + F * u) * (1 + F * v) - (1 + V * F + U * F**3) == F**2 * residual
    assert F * k == u**2 - V * u - j + residual
    scaled = F * j**2 * k - U**2 + U * V * j
    assert scaled == k * (2 * U + k - V * j) - j**3 + j**2 * residual
    assert F * j**2 * scaled - 2 * U**3 == (
        2 * U * (scaled - U * V * j) + F * (j**2 * k**2 - V * j**3 * k - j**5 + j**4 * residual)
    )


def parameters(s, h):
    assert s >= 800 and s % 2 == 0 and s % 3 != 2
    assert 0 < h < 1 << 29 and h % 6 == 5
    f = sparse_depth(s)
    a = s - f
    e = 5 * f - 4 * s + 64
    assert a >= 160 and 32 <= e <= 36 and (a - 63 - e) % 3
    # The relative error only decreases as a or e increases.
    assert 40 * 2 ** (116 - 2 * 32 - 64) + 2 ** (58 - 160 // 2) + 2 ** (64 - 3 * 160 // 2) < 1
    n = 1 + (gmp.mpz(h) << (3 * s - 64)) + (gmp.mpz(h) << s)
    assert n % 12 == 5 and gmp.bit_scan1(n - 1) == s
    assert n.bit_length() + 2 < 3 * s
    return n, f


def reduce_three(value, s, h, mask):
    """Return value / 2^(3s) modulo n, using only signed shifts and word products."""
    for _ in range(3):
        low = h * (value & mask)
        value = (value >> s) - low - (low << (2 * s - 64))
    return value


def chain(s, h, n, f):
    radix = gmp.mpz(1) << (3 * s)
    mask = (gmp.mpz(1) << s) - 1
    seed = (gmp.powmod(3, h, n) * radix) % n
    value = seed
    for _ in range(2 * s - 64):
        value = reduce_three(value * value, s, h, mask)
    assert -n < value < n
    value = reduce_three((value % n) * seed, s, h, mask)
    for _ in range(s - f):
        value = reduce_three(value * value, s, h, mask)
    witness = reduce_three(value % n, s, h, mask) % n
    for _ in range(f - 1):
        value = reduce_three(value * value, s, h, mask)
    assert -n < value < n
    residue = reduce_three(value % n, s, h, mask) % n
    return witness, residue


def controls():
    # Compare all decisions including composites divisible by small primes.
    for s, positive in ((820, 2543), (828, 4193), (1032, 881)):
        cases = [*range(5, 101, 6), positive - 6, positive, positive + 6]
        hits = []
        for h in cases:
            n, f = parameters(s, h)
            witness, residue = chain(s, h, n, f)
            assert witness == pow(3, int((n - 1) >> f), int(n))
            assert residue == gmp.powmod(3, (n - 1) // 2, n)
            assert residue == pow(int(witness), 1 << (f - 1), int(n))
            accepted = residue == n - 1
            assert accepted == bool(fmpz(int(n)).is_prime())
            if accepted:
                hits.append(h)
        assert hits == [positive]
        print("s, f, cases, accepted", s, f, len(cases), hits)


def whole_power(s, h):
    n, f = parameters(s, h)
    times = []
    for _ in range(3):
        start = process_time()
        _, residue = chain(s, h, n, f)
        middle = process_time()
        reference = gmp.powmod(3, (n - 1) // 2, n)
        finish = process_time()
        assert reference == residue
        times.append((middle - start, finish - middle))
    sparse, direct = [median(group) for group in zip(*times, strict=True)]
    print(
        "Whole exponent, bits, three-sample median CPU seconds, ratio",
        n.bit_length(),
        sparse,
        direct,
        direct / sparse,
    )


def benchmark(s, h, repeats):
    n, f = parameters(s, h)
    seed = gmp.random_state(2310)
    mask = (gmp.mpz(1) << s) - 1
    times = []
    for _ in range(repeats):
        x = gmp.mpz_urandomb(seed, n.bit_length() - 1)
        assert 0 < x < n
        start = process_time()
        transformed = reduce_three(x * x, s, h, mask)
        mid = process_time()
        ordinary = x * x % n
        end = process_time()
        assert -n < transformed < n
        assert (transformed << (3 * s)) % n == ordinary
        times.append((mid - start, end - mid))
    sparse, direct = [median(group) for group in zip(*times, strict=True)]
    print(
        "Bits, h, check depth, samples, sparse and ordinary CPU seconds, ratio",
        n.bit_length(),
        h,
        f - 1,
        repeats,
        sparse,
        direct,
        direct / sparse,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    ctx.threads = 1
    started = process_time()
    identities()
    controls()
    whole_power(8190, 6 * SIZE - 7)
    benchmark(8190, 5, 100)
    benchmark(32766, 6 * SIZE - 7, 20)
    benchmark(S, 6 * SIZE - 7, 1)
    print("CPU seconds", process_time() - started)
