"""Project one positive cyclic square onto the signed prime grid."""

from math import gcd
from time import process_time

from flint import ctx, fmpz, fmpz_poly

from grid_parallel_pellnormread import WIDTH, M, certified, lift, positions
from grid_strip_holdout import small_primes

BITS = M + 28
STEP = 1 << 24


def code(x):
    """Two bins per power of two, with a break halfway across the interval."""
    j = x.bit_length() - 1
    return 2 * j + (2 * x >= 3 << j)


def threshold(n, bits):
    modulus = 1 << bits
    assert bits % 2 == 1 and 1 < n < 3 * modulus // 4 and gcd(n, 6) == 1
    if 3 * n < modulus:
        return 2 * bits - 4
    assert n % 3 == 2
    if 2 * n < modulus:
        return 2 * bits - 3
    return 2 * bits - 2


def cyclic_product(left, right, size):
    product = left * right
    return product.truncate(size) + product.right_shift(size)


def row(bits, step, lower=1):
    """Positive input in powers-of-three order, identifying x and -x."""
    modulus = 1 << bits
    length = modulus // 4
    top = 2 * bits
    values = [0] * length
    short = [0] * length
    index = {}
    power = 1
    for i in range(length):
        x = min(power, modulus - power)
        index[x] = i
        if lower < x and x % 3 and 4 * lower * x < 3 * modulus and 20 * x < 3 * modulus:
            values[i] = 1 << (step * (top - code(x)))
            if 4 * x * x < 3 * modulus:
                short[i] = values[i]
        power = 3 * power % modulus
    assert power == 1 and len(index) == length
    return values, short, index


def full_grids():
    tried = set()
    primes = set()
    for bits in (7, 9, 11, 13, 15, 17):
        modulus = 1 << bits
        size = modulus // 4
        step = bits
        start = process_time()
        values, short, index = row(bits, step)
        poly = fmpz_poly(values)
        square = cyclic_product(poly, poly, size)
        elapsed = process_time() - start
        band = cyclic_product(fmpz_poly(short), poly, size)
        reverse = fmpz_poly([values[0]] + values[:0:-1])
        ratio = cyclic_product(poly, reverse, size)
        start_direct = process_time()
        truth = {
            n: bool(fmpz(n).is_prime())
            for n in range(5, 3 * modulus // 4, 2)
            if n % 3 and (3 * n < modulus or n % 3 == 2)
        }
        direct_elapsed = process_time() - start_direct
        tested = hits = missed = extra = 0
        for n, prime in truth.items():
            i = index[min(n, modulus - n)]
            cut = step * (4 * bits - threshold(n, bits))
            assert prime == (square[i].bit_length() <= cut) == (band[i].bit_length() <= cut)
            substitute = ratio[i].bit_length() <= cut
            missed += prime and not substitute
            extra += substitute and not prime
            tested += 1
            hits += prime
            tried.add(n)
            if prime:
                primes.add(n)
        print(
            "Bits, tested, primes, ratio errors by type, square and direct seconds",
            bits,
            tested,
            hits,
            missed,
            extra,
            round(elapsed, 5),
            round(direct_elapsed, 5),
        )
    assert (len(tried), len(primes)) == (23_665, 6_993)
    assert (missed, extra) == (6174, 1910)
    print("Distinct inputs and primes", len(tried), len(primes))


def signed_grids():
    """Check coefficient addressing using the original signed labels and their proofs."""
    cases = hits = screened = selected_primes = 0
    for m, b in ((5, 4), (7, 4), (7, 6), (9, 6), (9, 8), (11, 6)):
        q = 1 << m
        a = 1 << b
        bits = m + b
        size = q * a // 4
        shift = lift(m, a)
        values, _, index = row(bits, bits)
        poly = fmpz_poly(values)
        square = cyclic_product(poly, poly, size)
        lower = 1 << (b // 2)
        trimmed = fmpz_poly(row(bits, bits, lower)[0])
        screened_square = cyclic_product(trimmed, trimmed, size)
        trial = list(small_primes(lower))
        for r in positions(a):
            target = abs(1 + r * q)
            i = (q // 4) * shift * r % size
            assert i == index[min(target, 4 * size - target)]
            cut = bits * (4 * bits - threshold(target, bits))
            prime = bool(fmpz(target).is_prime())
            assert prime == certified(q, r) == (square[i].bit_length() <= cut)
            if all(target % p for p in trial):
                assert prime == (screened_square[i].bit_length() <= cut)
                screened += 1
                selected_primes += prime
            hits += prime
            cases += 1
    assert (cases, hits, screened, selected_primes) == (345, 105, 223, 105)
    print(
        "Signed labels, primes, screened labels, screened primes",
        cases,
        hits,
        screened,
        selected_primes,
    )


def limits():
    assert M == 332_192_807 and WIDTH == 1 << 28 and BITS % 2 == 1
    assert lift(M, WIDTH) == 146_812_181
    small_count = sum(1 for _ in small_primes(1 << 22))
    assert small_count == 295_947
    # At most 2^((BITS+1+s)/22 + 4 pi(2^22)) divisors at code excess s.
    assert all((e + 1) ** 22 <= 16**22 * 2**e for e in range(64))
    # From e=63 the successive growth of e+1 is below that of 2^(e/22).
    assert 65**22 < 2 * 64**22
    # At most 2^(2+s) possible products. Double the first term to bound the sum.
    saving = STEP - 4 - 4 * small_count - (BITS + 2 + 21) // 22
    assert saving == 493_749
    print("Guaranteed bits below threshold for any prime", saving)
    print("Largest exponent tag and its bits", 2 * BITS * STEP, (2 * BITS * STEP).bit_length())
    # The weight at x=5 alone forces this Fourier error budget.
    print("Bits for adversarial relative Fourier errors", STEP * (2 * BITS - 4 - 2 * code(5)))
    print("Range of the smaller operand below 2^", (BITS + 1) // 2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the checks")
    ctx.threads = 1
    limits()
    full_grids()
    signed_grids()
