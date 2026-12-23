"""Reduced checks of the Jacobi signs at earlier Proth checkpoints."""
from math import gcd, isqrt, prod

import gmpy2 as g
from flint import fmpz

from grid_affine_word_orientation import orientation


def signs(value, roots, modulus):
    return [g.jacobi(value - root, modulus) for root in roots]


def check_pairs(parent, child):
    half = len(child) // 2
    for a in range(half):
        assert child[a] * child[a + half] == parent[2 * a]


def zero_in_two_levels(n, roots, h):
    m = len(roots)
    ell = m.bit_length() - 1
    first = signs(g.powmod(3, (n - 1) // (m << h), n), roots, n)
    second = signs(g.powmod(3, (n - 1) // (m << (h + 1)), n), roots, n)
    check_pairs(first, second)
    zero = 0 in first or 0 in second
    collapsed = g.powmod(3, (n - 1) // (m << (h - ell)), n)
    assert zero == (g.gcd(collapsed - 1, n) > 1)
    return zero


def affine_rank(vectors):
    """Use a binary elimination of sign differences from the first row."""
    basis = {}
    for row in vectors[1:]:
        value = row ^ vectors[0]
        while value:
            pivot = value.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = value
                break
            value ^= basis[pivot]
    return len(basis)


def local_controls(width, count=320):
    """Realize the shift relation and the original exponents modulo a prime."""
    d = shift = 32
    size = 2 * d * width
    m = 4 * d
    ell = m.bit_length() - 1
    depth = ell + 2
    order = m << depth
    twos = 160
    row_twos = (twos - shift) // size
    assert twos == row_twos * size + shift and width in (1, 2)
    j = orientation(d, 1)
    j_inverse = pow(j, -1, m)
    vectors = []
    for index in range(100_000):
        v = 1 + 3 * order * index
        p = g.mpz(1 + (v << twos))
        assert v < 1 << twos
        if not g.is_prime(p):
            continue
        # Exact Proth certificate for every retained p.
        assert g.powmod(3, (p - 1) // 2, p) == p - 1
        if width == 2 and g.powmod(2, (p - 1) // 4, p) != 1:
            continue

        target = g.powmod(3, (p - 1) // m, p)
        root = g.powmod(target, j_inverse, p)
        roots = [g.powmod(root, a, p) for a in range(m)]
        square_root_two = (roots[d // 2] + roots[-d // 2]) % p
        t_residue = root * g.invert(square_root_two, p) % p
        residue = t_residue
        if width == 2:
            residue = int(fmpz(int(t_residue)).sqrtmod(int(p)))

        # b = 2^row_twos v q with q = 1 mod 3M and b = residue mod p.
        scale = v << row_twos
        offset = (residue - scale) * g.invert(scale * 3 * order, p) % p
        base = scale * (1 + 3 * order * offset)
        t = base ** width
        radicand = 2 * t * t
        x = g.powmod(radicand, d // 4, p)
        assert t % 3 == 1 and t % 4 == 0
        assert t * (x - x ** 3) % p == root
        n_minus_one = base ** size << shift
        assert (1 + n_minus_one) % p == 0
        assert (n_minus_one - (p - 1)) % (order * (p - 1)) == 0
        chain = [g.powmod(3, n_minus_one // order, p)]
        for _ in range(depth):
            chain.append(chain[-1] ** 2 % p)
        chain.reverse()
        assert chain[0] == target

        terminal = [g.jacobi(1 - g.powmod(target, r, p), p)
                    for r in range(1, m, 4)]
        if width == 2:
            assert prod(terminal) == 1
        for h in range(2, ell + 1):
            values = signs(chain[h], roots, p)
            step = m >> h
            for a in range(step):
                r = (1 - (a << h) * j_inverse) % m
                assert prod(values[a::step]) == terminal[(r - 1) // 4]

        first = signs(chain[ell + 1], roots, p)
        second = signs(chain[ell + 2], roots, p)
        check_pairs(first, second)
        combined = terminal + first + second
        assert 0 not in combined
        vectors.append(sum(1 << i for i, sign in enumerate(combined) if sign < 0))
        if len(vectors) == count:
            break
    assert len(vectors) == count
    rank = affine_rank(vectors)
    assert rank == m // 4 - (width == 2) + m + m // 2
    print("B, local primes, signs, affine rank", width, count, len(combined), rank)


def reduced_controls():
    """Check the zero criterion on integer labels before and after trial division."""
    small_primes = g.primorial(1 << 16)
    total = primes = survivors = 0
    early = late = early_survivors = late_survivors = 0
    for size, shift in ((32, 8), (32, 16), (64, 8), (64, 16), (64, 24), (64, 32)):
        d = gcd(size, shift)
        m = 4 * d
        ell = m.bit_length() - 1
        for row_twos in range(3, 10):
            for odd in range(5, min(1 << row_twos, 64), 2):
                if odd % 3 == 0 or any(odd % (r * r) == 0 for r in range(5, isqrt(odd) + 1)):
                    continue
                base = odd << row_twos
                n = g.mpz(1 + (base ** size << shift))
                t = base ** (size // (2 * d)) << ((shift // d - 1) // 2)
                x = g.powmod(2 * t * t, d // 4, n)
                root = t * (x - x ** 3) % n
                roots = [g.powmod(root, a, n) for a in range(m)]
                assert roots[m // 2] == n - 1
                prime = g.powmod(3, (n - 1) // 2, n) == n - 1
                assert prime == (g.powmod(3, (n - 1) // m, n) ==
                                 roots[orientation(d, t % 3)])
                twos = row_twos * size + shift
                early_zero = zero_in_two_levels(n, roots, twos - ell - 2)
                late_zero = zero_in_two_levels(n, roots, ell + 1)
                assert not (early_zero and not late_zero)
                assert not (prime and late_zero)
                survives = g.gcd(n, small_primes) == 1
                total += 1
                primes += prime
                early += early_zero
                late += late_zero
                survivors += survives
                early_survivors += survives and early_zero
                late_survivors += survives and late_zero
    print("Labels, certified primes, early zeros, late zeros", total, primes, early, late)
    print("Trial survivors, early zeros, late zeros", survivors, early_survivors, late_survivors)


if __name__ == "__main__":
    local_controls(1)
    local_controls(2)
    reduced_controls()
