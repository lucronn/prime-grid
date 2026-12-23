"""Check an order-lifting boundary for quartic tests on broad Proth grids."""

from math import gcd, prod
from random import Random

from flint import ctx, fmpz, fmpz_poly

from grid_parallel_pelldiskmiddensejointtest import square_roots

Q = 166_096_406
S = 128
R = S + 1
COUNT_BITS = 27
X = fmpz_poly([0, 1])


def budget():
    assert 10**8651 < 2**28738
    assert 100_000_000 * 28738 < (2 * Q - 1) * 8651
    assert Q % 2 == 0
    # Rounding and all the translated addresses fit in the interval.
    assert Q - 6 > COUNT_BITS + 1
    assert (4 * (Q + 1) + 32) < 2 ** (S - COUNT_BITS - 71)
    assert R - 3 == 126 and 2 * Q - 1 > 2**28
    assert 5 * (2**52 + 1) + 3 < 2**56
    lost = R + (R - 3) + 56 - 28 + COUNT_BITS + 4
    assert lost == 314
    print("Grid bound, negative exponent", Q - lost - 1_000_000 - 100 - 78)
    ell = 1_297_629
    assert 128 * (2 * ell - 1) * 8651 > 100_000_000 * 28738
    assert 128 * (ell + 32) + 1 < 2**52
    print("Power grid, negative exponent", ell - lost - 7 - 1_000_000 - 100 - 78)


def proth_block(q, width, rng):
    """Pick a pairwise coprime subbatch for the reduced CRT replay."""
    start = rng.randrange((2 ** (q - 1) + 4) // 6, (2**q - 2) // 6 - width)
    modulus = 1
    labels = {}
    for j in range(width):
        k = 1 + 6 * (start + j)
        assert 2 ** (q - 1) <= k < 2**q
        n = 1 + (k << q)
        if gcd(modulus, n) == 1:
            modulus *= n
            labels[n] = k
    return modulus, labels


def pooled():
    rng = Random(193013)
    total = hits = batches = 0
    for q in range(16, 40, 2):
        for s in (q - 3, q - 1):
            modulus, labels = proth_block(q, 32, rng)
            z = 0
            for n, k in labels.items():
                root = pow(3, k << (q - s), n)
                cofactor = modulus // n
                z += root * cofactor * pow(cofactor, -1, n)
                good = pow(root, 2 ** (s - 1), n) == n - 1
                assert good == bool(fmpz(n).is_prime())
            z %= modulus
            polynomial = X**4 - z
            for _ in range(s + 1):
                polynomial = square_roots(polynomial, modulus)
            value = int(polynomial(-1)) % modulus
            assert value == pow(1 + pow(z, 2 ** (s - 1), modulus), 4, modulus)
            expected = [n for n in labels if fmpz(n).is_prime()]
            assert gcd(value, modulus) == prod(expected)
            batches += 1
            total += len(labels)
            hits += len(expected)
    print("Batches, retained labels, prime occurrences", batches, total, hits)


def boundary():
    """Check every branch one level below the exact quartic construction."""
    probes = hits = trials = 0
    primes = []
    for q in (6, 8, 10, 12):
        for k in range(1, 2**q, 6):
            n = 1 + (k << q)
            if 2 * k >= 2**q and fmpz(n).is_prime():
                primes.append(n)
    for r in range(4, 8):
        e = 2 ** (r - 3)
        for c in range(1, 129):
            # The full polynomial norm is the fourth power of this resultant.
            norm = int((X**e + 1).resultant((X + c) ** (2 * e) + 1))
            assert norm != 0
            for p in primes:
                root = pow(3, (p - 1) // (2 * e), p)
                assert pow(root, e, p) == p - 1
                found = False
                for j in range(1, 2 * e, 2):
                    z = pow(root, j, p)
                    hit = pow(z + c, 2 * e, p) == p - 1
                    probes += 1
                    if hit:
                        polynomial = X**4 - (z + c)
                        for _ in range(r):
                            polynomial = square_roots(polynomial, p)
                        assert int(polynomial(-1)) % p == 0
                        hits += 1
                        found = True
                assert found == (norm % p == 0)
                trials += 1
    print("Prime/shift trials, branch probes, hits", trials, probes, hits)


def automatic():
    """Use a generalized Fermat family with a built-in order certificate."""
    total = primes = 0
    for u in range(1, 5):
        degree = 2**u
        for ell in range(6, 11):
            for w in range(1, 2**ell, 6):
                if 2 * w < 2**ell:
                    continue
                root = w << ell
                n = root**degree + 1
                polynomial = X**4 - root
                for _ in range(u + 2):
                    polynomial = square_roots(polynomial, n)
                assert int(polynomial(-1)) % n == 0
                polynomial = square_roots(polynomial, n)
                assert int(polynomial(-1)) % n == 16
                if fmpz(n).is_prime():
                    lifted = pow(3, (n - 1) // (4 * degree), n)
                    assert pow(lifted, 2 * degree, n) == n - 1
                    primes += 1
                total += 1
    print("Built-in roots, genuine primes", total, primes)


if __name__ == "__main__":
    ctx.threads = 1
    budget()
    pooled()
    boundary()
    automatic()
