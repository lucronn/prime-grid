"""Check the fixed cubic certificate on scaled grids and bound the full grid symbolically."""
from math import isqrt
from time import process_time

from flint import arb, ctx, fmpz


E = 332192833
R = 104795152
J = 131675022


def odd_root(e, r):
    """Solve 13*x^2 = 2^e - 1 mod 3^r by Newton doubling, choosing 0 < odd x < 3^r."""
    root = 1
    modulus = 3
    precision = 1
    while precision < r:
        precision = min(2 * precision, r)
        modulus = 3**precision
        error = 13 * root**2 + 1 - pow(2, e, modulus)
        root = (root - error * pow(26 * root, -1, modulus)) % modulus
    return root if root % 2 else modulus - root


def lucas_pass(n, r):
    """Compute V_((n-1)/3) with V_1 = -1/13 using a ladder followed by triplings."""
    index, remainder = divmod(n - 1, 3**r)
    assert not remainder and r >= 1
    trace = -pow(13, -1, n) % n
    x, y = 2, trace
    for bit in bin(index)[2:]:
        mixed = (x * y - trace) % n
        if bit == "0":
            x, y = (x * x - 2) % n, mixed
        else:
            x, y = mixed, (y * y - 2) % n
    for _ in range(r - 1):
        x = x * ((x * x - 3) % n) % n
    return x == n - 1


def pair_factor(n, modulus):
    """Check the two possible signs for a product of (modulus*u+s)(modulus*v+s)."""
    quotient = (n - 1) // modulus
    for sign in (1, -1):
        total = sign * quotient % modulus
        product = (quotient - sign * total) // modulus
        discriminant = total**2 - 4 * product
        if discriminant < 0 or product <= 0 or total == 0:
            continue
        root = isqrt(discriminant)
        if root**2 == discriminant:
            divisor = modulus * ((total - root) // 2) + sign
            assert 1 < divisor < n and n % divisor == 0
            return divisor
    return None


def is_prime_on_progression(n, r):
    """Decide primality when 13 has the prescribed cubic reciprocity role."""
    if r < 2 or n <= 1 or n % 2 == 0 or pow(n, 4, 13) in (0, 1):
        raise ValueError("Require r >= 2 and an odd n > 1 noncubic modulo 13")
    modulus = 3**r
    if n % modulus != 1 or 4 * n >= modulus**3:
        raise ValueError("Require n = 1 mod 3^r and 4n < 3^(3r)")
    return lucas_pass(n, r) and pair_factor(n, modulus) is None


def check_prime_character(n, e):
    """At a known prime, check the actual cubic character using a square root of -3."""
    omega = (pow(-3, (n + 1) // 4, n) - 1) * pow(2, -1, n) % n
    assert (omega**2 + omega + 1) % n == 0
    alpha = (3 * omega - 1) * pow(3 * omega**2 - 1, -1, n) % n
    assert pow(alpha, (n - 1) // 3, n) == pow(omega, 2 * e, n)


def scaled_grids():
    cases = primes = 0
    for e in range(5, 86, 2):
        if e % 3 == 0:
            continue
        r = 1
        while 3**(3 * r) <= 4 * 2**e:
            r += 1
        modulus = 3**r
        root = odd_root(e, r)
        assert 0 < root < modulus and root % 2
        assert (2**e - 13 * root**2) % modulus == 1
        limit = isqrt(2**e // 26)
        first = -((limit + root) // (2 * modulus))
        last = (limit - root) // (2 * modulus)
        labels = range(first, last + 1)
        if e <= 33:
            direct = {x for x in range(1, limit + 1, 2)
                      if (2**e - 13 * x**2) % modulus == 1}
            assert direct == {abs(root + 2 * modulus * j) for j in labels}
        for j in labels:
            x = root + 2 * modulus * j
            n = 2**e - 13 * x**2
            assert 2**(e - 1) < n < 2**e and n % modulus == 1
            prime = bool(fmpz(n).is_prime())
            assert is_prime_on_progression(n, r) == prime
            if prime:
                check_prime_character(n, e)
            cases += 1
            primes += prime
    print("scaled candidates, primes", cases, primes)


def composite_controls():
    # These products share the target residues and order conditions.
    for r, sign, u, v in ((21, 1, 8454, 22544), (22, -1, 34206, 91216)):
        modulus = 3**r
        q, p = modulus * u + sign, modulus * v + sign
        n = p * q
        assert fmpz(p).is_prime() and fmpz(q).is_prime()
        assert n % 8 == 3 and n % 13 == 2 and n % modulus == 1
        assert 4 * n < modulus**3 and lucas_pass(n, r)
        assert not is_prime_on_progression(n, r)
        assert pair_factor(n, modulus) == q
        print("Lucas false positive rejected", n, q, p)


def class_number(p):
    """Count reduced positive forms of fundamental discriminant -13*p."""
    count = 0
    for a in range(1, isqrt(13 * p // 3) + 1):
        for b in range(1 - a, a + 1):
            c, remainder = divmod(b**2 + 13 * p, 4 * a)
            if remainder == 0 and (a < c or (a == c and b >= 0)):
                count += 1
    return count


def small_order_checks():
    count = 0
    for e in (5, 7, 9, 13, 15, 19):
        assert fmpz(e - 2).is_prime()
        seen = set()
        for x in range(1, 1 + isqrt(2**e // 13), 2):
            if x % 3 == 0:
                continue
            n = 2**e - 13 * x**2
            odd = [int(p) for p, k in fmpz(n).factor() if k % 2]
            if len(odd) == 1:
                p = odd[0]
                assert p % 24 == 19 and p not in seen
                seen.add(p)
                assert class_number(p) % (2 * (e - 2)) == 0
                count += 1
    print("reduced-form class numbers checked", count)


def pair_count(bound):
    """Count positive pairs with product at most bound, coprime to three."""
    def hyperbola(n):
        root = isqrt(n)
        return 2 * sum(n // k for k in range(1, root + 1)) - root**2
    return hyperbola(bound) - 2 * hyperbola(bound // 3) + hyperbola(bound // 9)


def prize_bounds():
    assert E % 12 == 1 and all((E - 2) % k for k in range(2, isqrt(E - 2) + 1))
    ctx.prec = 125
    span = (arb(2)**E / 26).sqrt() / arb(3)**R
    digits = arb(2).log() / arb(10).log() * (E - 1)
    margin = 3 * R * arb(3).log() / arb(2).log() - E
    assert 2 * J + 1 < span < 2 * J + 2
    assert 100000006 < digits < 100000007
    assert 166096325 < margin < 166096326
    bound = isqrt(13 * 2**51 // 3)
    upper = (pair_count(bound) - pair_count(bound // 4)
             - pair_count(bound // 25) + pair_count(bound // 100))
    assert upper < 2 * (E - 2)
    print("span, guaranteed label count", span, 2 * J + 1)
    print("log10(size lower bound), log2(M^3 / 2^E)", digits, margin)
    print("class bound, upper, required", bound, upper, 2 * (E - 2))


if __name__ == "__main__":
    started = process_time()
    scaled_grids()
    composite_controls()
    small_order_checks()
    prize_bounds()
    print("CPU seconds", round(process_time() - started, 4))
