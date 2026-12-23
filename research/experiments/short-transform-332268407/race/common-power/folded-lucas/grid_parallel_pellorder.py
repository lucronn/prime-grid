"""Check the diagonal prime certificate on smaller inputs and count full-size work."""

from hashlib import sha256
from statistics import median
from time import process_time

import gmpy2
from flint import ctx, fmpz, fmpz_mpoly_ctx

from grid_circle_certified import discriminant_allows_prime
from grid_parallel_pelldiagonal import LAST, diagonal, sizes


def coefficients(t):
    d = 9 * t**4 + 216 * t**3 + 1902 * t**2 + 6744 * t + 5009
    tail = 3068 * t**2 + 1360 * t - 516
    return d, tail


def identities():
    # Carry the residual throughout so the identities hold as formal polynomials.
    q, g, u, j = fmpz_mpoly_ctx.get(("q", "g", "u", "j")).gens()
    t, r, order = q * g**2, q * g, q**3 * g**7
    d, tail = coefficients(t)
    m = j + 12288 * q
    four_v = j * order + r * tail - 4 * u
    residual = u * four_v - r**2 * d + m
    four_n = 4 + t**4 * (t**4 * d + tail - 12288 * t**3)
    assert (1 + u * order) * (4 + four_v * order) - four_n == order**2 * residual

    ell = (j * g**2 + 3068) * u - r * (9 * t**2 + 216 * t + 1902)
    assert r * t**2 * ell == (
        r * t * (6744 * r - 1360 * u) + r * (5009 * r + 516 * u) + 4 * u**2 - m + residual
    )
    w = j * u
    h = w - 9 * r**3 - 216 * q * r
    assert g**2 * h == 1902 * r - 3068 * u + ell
    k = j * h + 27612 * q**2 * r
    assert g**2 * k == r * (1902 * j - 662688 * q) + j * ell - 3068 * h

    diff = w - 9 * r**3
    main = 1902 * j**2 - 674928 * q * j + 84713940 * q**2
    error = (
        6744 * j**2 * r**2 * t
        - 1360 * j * diff * r * t
        + 5009 * j**2 * r**2
        + 516 * j * w * r
        + 4 * diff * (w + 9 * r**3)
        - m * j**2
    )
    assert (j * g**2 + 3068) * k * r * t**2 == main * r**2 * t**2 + error + j**2 * residual
    integer = 767 * q * ell - 340 * h
    assert g**2 * r * t * integer == (
        4525968 * r**2 * t
        - 340 * ell * r * t
        + 767 * r * (5009 * r + 516 * u)
        + 767 * (4 * u**2 - m + residual)
    )
    print("Symbolic split and both branch identities verified")


def verify(n, p, f, slack, witness):
    x = gmpy2.powmod(witness, p ** (f - 1), n)
    return x != 1 and gmpy2.powmod(x, p ** (slack + 1), n) == 1


def legacy_proof(n, t, p):
    # The earlier cube-root criterion gives a separate certificate of each positive.
    order = 2 * t**4
    k, remainder = divmod(int(n) - 1, order)
    assert not remainder and n < order**3 and discriminant_allows_prime(k, order)
    for base in (2, 3, 5, 7, 11):
        x = gmpy2.powmod(base, (n - 1) // p, n)
        if gmpy2.powmod(x, p, n) != 1:
            return False
        if gmpy2.gcd(x - 1, n) == 1:
            return True
    raise AssertionError("No decisive base in the control set")


def controls():
    # Deliberately selected prime cases with the adjacent exponents as controls.
    for p, middle in ((5, 34), (6269, 18), (11213, 12), (19541, 18)):
        assert p % 8 == 5 and fmpz(p).is_prime()
        for d in range(middle - 1, middle + 2):
            assert p**d >= (1 << 60) * p**6
            t = p ** (2 * d + 1)
            n = gmpy2.mpz(diagonal(t))
            f = 7 * d + 3
            assert p ** (3 * f) < n
            positive = legacy_proof(n, t, p)
            assert positive == (d == middle)
            if p == 5:
                assert positive == bool(fmpz(int(n)).is_prime())
            slack = 1
            exponent, rem = divmod(n - 1, p ** (f + slack))
            assert rem == 0
            w = gmpy2.powmod(2, exponent, n)
            assert verify(n, p, f, slack, w) == positive
            assert not verify(n, p, f, slack, 1)
            assert not verify(n, p, f, slack, 0)
            if positive:
                print("Certified p, d, bits", p, d, n.bit_length())
    # Base 10 has one fewer factor of five than the old check requires.
    n = gmpy2.mpz(diagonal(5**69))
    assert gmpy2.powmod(10, (n - 1) // 5, n) == 1
    assert gmpy2.powmod(10, (n - 1) // 25, n) != 1
    f = 7 * 34 + 3
    for slack in (0, 1, 35):
        exponent = (n - 1) // 5 ** (f + slack)
        direct = (n - 1) // 5 ** (slack + 1)
        timings = []
        for _ in range(9):
            start = process_time()
            witness = gmpy2.powmod(10, exponent, n)
            middle = process_time()
            accepted = verify(n, 5, f, slack, witness)
            end = process_time()
            x = gmpy2.powmod(10, direct, n)
            same = x != 1 and gmpy2.powmod(x, 5 ** (slack + 1), n) == 1
            finish = process_time()
            assert accepted == same == (slack > 0)
            timings.append((middle - start, end - middle, finish - end))
        print(
            "Slack, accepted, median CPU ms for prepare, verify, direct",
            slack,
            accepted,
            [round(median(times) * 1000, 4) for times in zip(*timings, strict=True)],
        )


def binary_cost(power):
    return power.bit_length() - 1, power.bit_count() - 1


def full_cost():
    k = LAST
    a = (7 * k - 26) // 13
    f = 4 * k - a
    assert k % 2 and 2 * a > k and 5 ** (7 * k - 13 * a) >= 1 << 60
    five = gmpy2.mpz(5)
    t = five**k
    d, tail = coefficients(t)
    rem, residue = divmod(t**4 * d + tail - 12288 * t**3, 4)
    assert not residue and rem % 5
    n = t**4 * rem + 1
    digest = sha256(n.to_bytes((n.bit_length() + 7) // 8, "big")).hexdigest()
    assert digest == "fa9e99ed0a52058c501aec37844f294619ce9d33aa079bf04b9f486e8ab30401"
    assert sizes(k) == (100000088, n.bit_length())
    print("k, a, f, powers in q, g, g/q^6", k, a, f, 2 * a - k, k - a, 7 * k - 13 * a)
    print("Independent polynomial construction, digits, bits, SHA-256", *sizes(k), digest)
    check_power = five ** (f - 1)
    print(
        "Order bits, previous order bits", (5 * check_power).bit_length(), (2 * t**4).bit_length()
    )
    print("Prior supplied witness, main and terminal", binary_cost(t**4 // 5), binary_cost(5))
    print("Original exponent, terminal", binary_cost((n - 1) // 5), binary_cost(5))
    for slack in (0, 60):
        prepare = five ** (a - slack) * rem
        terminal = five ** (slack + 1)
        direct = (n - 1) // terminal
        assert prepare * check_power == direct and direct * terminal == n - 1
        print(
            "Slack, prepare, check, terminal, direct main",
            slack,
            *map(binary_cost, (prepare, check_power, terminal, direct)),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    ctx.prec = 128
    ctx.threads = 1
    start = process_time()
    identities()
    controls()
    full_cost()
    print("CPU seconds", process_time() - start)
