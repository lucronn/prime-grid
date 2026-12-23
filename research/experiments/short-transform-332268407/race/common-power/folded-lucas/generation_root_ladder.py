"""Dense radix-B root ladders for N = B^K+1. No prize-width powers."""
from itertools import product
from time import process_time

from flint import ctx, fmpz, fmpz_poly

ctx.threads = 1


def targets():
    k, a = 20, 223
    dimension = 1 << k
    low = 1 << 24
    count = sum(len(range(low + (r - low) % 6, 2 * low, 6)) for r in (1, 5))
    min_bits = a + 4 * 24
    assert min_bits * dimension * 3 > 10 * 100_000_000
    rungs = a * dimension - (k + 1)
    print("Labels, high-order rungs", count, rungs)
    for jump in (2, 4, 8, 16):
        def certified(bits, exponent):
            # Bound (2*c^2)^(1/jump) by the next power of two at v=2^24.
            rounded = (exponent + jump - 1) // jump
            upper = dimension * (1 << (2 * bits)) * (1 + (1 << rounded))
            return upper**jump <= 1 << (2 * min_bits)

        exponents = [min_bits, a % jump + 48 * (2 % jump)]
        limits = [max((b for b in range(1, 161) if certified(b, e)), default=None)
                  for e in exponents]
        print("Jump, raw and normalized bits", jump, *limits)
    for bits in (95, 64, 52, 24, 8, 1):
        twice_height = 2 * bits + k + 1
        gap = max(g for g in range(1, 10) if (2**g + 1) * twice_height <= 2 * min_bits)
        length = next(t for t in range(13)
                      if 5**(2**t) > 2**(2**t + 3 * twice_height))
        full, tail = divmod(rungs, length + gap)
        print("Bits, window, misses per window and total", bits, length + gap, gap,
              full * gap + max(0, tail - length))


def scaled_primes():
    for dimension in (4, 8, 16):
        for a in range(3, 81, 2):
            for v in range(1, 45, 2):
                if v % 3 == 0 or v**4 >= 2**a or (a + 4 * v.bit_length()) * dimension > 850:
                    continue
                radix = 2**a * v**4
                if fmpz(radix**dimension + 1).is_prime():
                    yield dimension, a, v, radix


def values(radix, dimension, bits):
    # Each polynomial has a unique signed expansion in this range.
    digits = range(1 - 2**bits, 2**bits)
    numbers = {0}
    for _ in range(dimension):
        numbers = {n * radix + c for n in numbers for c in digits}
    assert len(numbers) == len(digits)**dimension
    modulus = radix**dimension + 1
    numbers = {n % modulus for n in numbers if n}
    assert len(numbers) == len(digits)**dimension - 1
    return numbers


def energy(poly):
    return sum(int(c)**2 for c in poly.coeffs())


def controls():
    cases = comparisons = pairs = positive = probes = norm_checks = 0
    for dimension, a, v, radix in scaled_primes():
        cases += 1
        n = radix**dimension + 1
        s = (radix**(dimension // 4) - radix**(3 * dimension // 4)) % n
        t = 2**(a // 2) * v**2
        h = t * s % n
        assert s**2 % n == 2 and h**2 % n == radix
        assert pow(h, 2 * dimension, n) == n - 1
        # Recover the entire 2-primary chain at this prime.
        y = pow(3, v**(4 * dimension), n)
        chain = {}
        for j in range(a * dimension, 0, -1):
            chain[j] = y
            y = y * y % n
        assert chain[1] == n - 1
        first = (4 * dimension).bit_length() - 1
        assert {chain[first] * pow(radix, i, n) % n for i in range(2 * dimension)} == {
            h * pow(radix, i, n) % n for i in range(2 * dimension)}
        for j in range(1, 5):
            jump = 2**j
            scale = pow(s, a // jump, n) * v**(2 // jump) % n
            c = 2**((a % jump) // 2) * v**(2 % jump)
            assert pow(scale, jump, n) * c % n == t
            assert pow(chain[first + j], jump, n) == chain[first]
            comparisons += 1

        bits = 3 if dimension == 4 else 1
        possible = values(radix, dimension, bits)
        pairs += len(possible)**2
        for root in (radix, s):
            assert any(root * q % n in possible for q in possible)
            positive += 1

        # Multiplication by radix permutes the signed coefficient box.
        # Two cosets exhaust the primitive 8K-th roots.
        assert {radix * x % n for x in possible} == possible
        root = chain[first + 1]
        assert pow(root, 4 * dimension, n) == n - 1
        representatives = (root, root * h % n)
        assert len({r * pow(radix, i, n) % n for r in representatives
                    for i in range(2 * dimension)}) == 4 * dimension
        assert (dimension * 2**(2 * bits) * (1 + 2 * t))**2 < radix**2
        for scale, r in product((1, pow(s, a // 2, n) * v % n), representatives):
            target = r * pow(scale, -1, n) % n
            assert all(target * q % n not in possible for q in possible)
            probes += len(possible)

        # Force an exact lift, then add B-X to the observed numerator.
        # This keeps the modular step but makes the characteristic-zero
        # defect nonzero, with norm divisible by the candidate.
        x = fmpz_poly([0, 1])
        phi = x**dimension + 1
        for e in range(1, dimension):
            p, q = x**e + 1, x - 2
            p2, q2 = p**2 % phi, q**2 % phi
            assert (p**2 * q2 - q**2 * p2) % phi == 0
            damaged = p2 + radix - x
            defect = (p**2 * q2 - q**2 * damaged) % phi
            norm = abs(int(phi.resultant(defect)))
            assert norm and norm % n == 0
            bound = (energy(p) + energy(q))**2 * (energy(damaged) + energy(q2))
            assert norm**2 <= bound**dimension
            norm_checks += 1
    print("Scaled primes, normalized jumps, positive controls", cases, comparisons, positive)
    print("Nonzero ratio pairs, denominator probes, modular-only defects", pairs, probes,
          norm_checks)


if __name__ == "__main__":
    start = process_time()
    targets()
    controls()
    print(f"Python CPU {process_time() - start:.3f} s")
