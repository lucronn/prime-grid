"""Check cubic identities, neighboring resultants, and additive witnesses."""

from math import gcd
from time import process_time

from flint import ctx, fmpq_poly, fmpz, fmpz_poly

from grid_aurif_quintic import label


def cofactor(t):
    return 1 + 3 * t + 5 * t**2 + 5 * t**3


def cubic_checks():
    x = fmpq_poly([0, 1])
    f = label(x)
    z = (5 * x**2)**2 % f
    s = (1 + 2 * (z + z**4)) % f
    assert f == 1 + 5 * x * cofactor(x)
    assert (5 * cofactor(x) - s * z) % f == 0
    lifts = [x, x * (10 * x**2 + 5 * x + 2), -5 * x**3, -cofactor(x)]
    for j, image in enumerate(lifts, 1):
        sign = 1 if j in (1, 4) else -1
        assert image == (-sign * s * z ** (5 - j) / 5) % f
        assert label(image) % f == 0
    # No fractional linear expression maps x to the third conjugate.
    assert (-5 * x**4) % f == 5 * x**3 + 3 * x**2 + x + fmpq_poly([1]) / 5
    # A monomial hits the indicated conjugate exactly for odd degrees prime to 5.
    for d in range(1, 65):
        sign = 1 if d % 5 in (1, 4) else -1
        image = sign * 5 ** ((d - 1) // 2) * x**d % f
        assert (label(image) % f == 0) == (gcd(d, 10) == 1)
        if gcd(d, 10) == 1:
            assert image == lifts[d % 5 - 1]
            assert label(-image) % f != 0
    print("Cubic lifts and monomial degrees checked", len(lifts), 64)


def neighbor_checks():
    x = fmpz_poly([0, 1])
    f = label(x)
    expected = {
        (-1, -1): 41,
        (-1, 0): 641,
        (-1, 1): 7700351,
        (1, -1): 24121,
        (1, 0): 1,
        (1, 1): 31 * 4861,
    }
    for (sign, delta), value in expected.items():
        resultant = f.resultant(cofactor(sign * x + delta))
        assert resultant == 5**4 * value
        for p, _ in fmpz(value).factor():
            assert p % 6250 != 1
    print("Neighboring resultants checked", len(expected))


def smooth_image_checks():
    hits = []
    for a in range(30):
        for b in range(16):
            width = 2**a * 5**b
            for t in (width, -width):
                extra = 10 * t**2 + 5 * t + 2
                if extra.bit_count() == 1:
                    hits.append((t, t * extra, label(t)))
    assert hits == [(-2, -64, 251)]
    assert label(-64) % 251 == 0
    print("Smooth images of second cubic", hits)


def additive_witnesses(t, n):
    """All signs and offsets, deduplicated modulo the label."""
    offsets = (1, t, cofactor(t), cofactor(-t), 5 * t**2)
    candidates = set()
    ordinary = (1, 2, 5, pow(2, -1, n), pow(5, -1, n))
    # Horizontal and vertical scale factors in the level-five viewer.
    right = pow(2, 625, n)
    row_step = pow(5, 625, n)
    adjacent = (right, row_step * pow(right, -2, n), row_step * pow(right, -3, n))
    reverse = tuple(pow(value, -1, n) for value in adjacent)
    for scale in ordinary + adjacent + reverse:
        for sign in (-1, 1):
            for shift in (-1, 0, 1):
                base = cofactor((sign * scale * t + shift) % n) % n
                candidates.add(base)
                for offset in offsets:
                    candidates.add((base + offset) % n)
                    candidates.add((base - offset) % n)
    candidates |= {-w % n for w in candidates}
    candidates.discard(0)
    return candidates


def exact_order(w, n, width):
    return (
        pow(w, 5 * width, n) == 1
        and pow(w, 5 * width // 2, n) != 1
        and pow(w, width, n) != 1
    )


def witness_checks():
    primes = 0
    tested = 0
    matches = 0
    for a in range(2, 29):
        for b in range(1, 13):
            width = 2**a * 5**b
            if width < 256:
                continue
            for t in (width, -width):
                n = label(t)
                if not fmpz(n).is_prime():
                    continue
                control = pow(3, (n - 1) // (5 * width), n)
                assert exact_order(control, n, width)
                candidates = additive_witnesses(t, n)
                assert len(candidates) == 1444
                assert all(pow(w, 10, n) != 1 for w in candidates)
                primes += 1
                tested += len(candidates)
                matches += sum(exact_order(w, n, width) for w in candidates)
    assert (primes, tested, matches) == (27, 38988, 0)
    print("Prime controls, residues tested, exact-order matches", primes, tested, matches)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    cubic_checks()
    neighbor_checks()
    smooth_image_checks()
    witness_checks()
    print("CPU seconds", process_time() - start)
