"""Small exact controls for the Aurifeuillean quartic order criterion."""

from math import gcd, isqrt

from flint import fmpz


def quartic(x, sign):
    return 25 * x**4 + 25 * sign * x**3 + 15 * x**2 + 5 * sign * x + 1


def exceptional_x(u, sign):
    return 5 * u**3 - 5 * sign * u**2 + 3 * u - sign


def exception(x, sign):
    u = int(fmpz(x // 5).root(3)) + (sign == 1)
    return u > 0 and exceptional_x(u, sign) == x


def powers(x):
    """Prime powers in the small input parameter, with complementary multipliers."""
    for prime, exponent in fmpz(x).factor():
        yield int(prime), x // int(prime**exponent)


def ranges(x):
    even = False
    general = False
    for prime, h in powers(x):
        even |= prime == 2 and x % 4 == 0 and x**2 >= 9 * h**7
        general |= x >= 20 * h**7
    return even, general


def smooth(x):
    return all(p in (2, 5) for p, _ in powers(x))


def smooth_exception(x, sign):
    return (x, sign) == (40, -1) or exception(x, sign)


def check_order(n, order, primes, w):
    """Return the two equivalent certificate decisions within the proved ranges."""
    if pow(w, order, n) != 1:
        return False, False
    product = 1
    for p in primes:
        product = product * (pow(w, order // p, n) - 1) % n
    return gcd(product, n) == 1, product != 0


def check_descent(x, sign, u, v):
    k, remainder = divmod(u + v - sign, x)
    assert remainder == 0 and k % 5 == 3
    c = (k - 3) // 5
    assert u * v == x**2 + sign * x - c
    assert u < x and (k - 1) * u <= x
    a, b, direction = x, u, sign
    while b:
        assert a**2 + b**2 - k * a * b + direction * (a - b) == c
        other = k * b - direction - a
        assert 0 <= other < b
        a, b, direction = b, other, -direction
    t = isqrt(c)
    assert t * (t + 1) == c and a in (t, t + 1)
    assert (u**2 - sign * u - c) % x == 0


def check_splits(limit):
    splits = 0
    exceptional = 0
    for x in range(1, limit + 1):
        even, general = ranges(x)
        for sign in (-1, 1):
            n = quartic(x, sign)
            found = False
            for u in range(1, (isqrt(n) - 1) // (5 * x) + 1):
                complement, remainder = divmod(n, 5 * x * u + 1)
                if remainder:
                    continue
                v, remainder = divmod(complement - 1, 5 * x)
                assert remainder == 0 and v >= u
                check_descent(x, sign, u, v)
                splits += 1
                assert not even
                if general:
                    assert exceptional_x(u, sign) == x
                if smooth(x):
                    assert smooth_exception(x, sign)
                found |= exceptional_x(u, sign) == x
            assert found == exception(x, sign)
            exceptional += found
    print(f"X <= {limit}: {splits} congruent splits, {exceptional} cubic exceptions")


def check_witnesses(limit):
    counts = dict(even=0, general=0, smooth=0, eligible=0, prime=0, accepted=0)
    for x in range(1, limit + 1):
        even, general = ranges(x)
        zeta = 5 * x**2
        assert quartic(x, 1) * quartic(x, -1) == sum(zeta**j for j in range(5))
        for sign in (-1, 1):
            counts["even"] += even
            counts["general"] += general
            covered_smooth = smooth(x) and not smooth_exception(x, sign)
            counts["smooth"] += covered_smooth
            if not (covered_smooth or even or (general and not exception(x, sign))):
                continue
            counts["eligible"] += 1
            n = quartic(x, sign)
            assert pow(zeta, 5, n) == 1 and gcd(zeta - 1, n) == 1
            prime = bool(fmpz(n).is_prime())
            counts["prime"] += prime
            for order in ([5 * x, x] if x % 5 else [5 * x]):
                primes = [p for p, _ in powers(order)]
                accepted = False
                for base in range(2, 65):
                    w = pow(base, (n - 1) // order, n)
                    strong, weak = check_order(n, order, primes, w)
                    assert strong == weak
                    if primes == [5]:
                        assert strong == (pow(w, x, n) in {pow(zeta, j, n) for j in range(1, 5)})
                    if strong:
                        accepted = True
                        break
                assert accepted == prime, (x, sign, order, prime)
            counts["accepted"] += accepted
    print(f"X <= {limit}: {counts}")


def check_lucas():
    assert [r for r in range(20) if pow(2, r, 25) == 12] == [9]
    assert all((5 * t * (t + 1) + 2) % 11 != pow(2, 9, 11) for t in range(11))
    assert quartic(40, -1) == 3001 * 20801 and fmpz(3001).is_prime()
    assert 20801 % 11 == 0
    assert check_order(quartic(40, -1), 200, [2, 5], 47800699) == (False, True)
    for t in range(128):
        k = 5 * t * (t + 1) + 3
        s = [0, 1]
        for _ in range(64):
            s.append(k * s[-1] - s[-2])
        d = {n: s[n // 2 + 1] - s[n // 2] for n in range(1, 65, 2)}
        if t == 0:
            assert (s[9], d[15], d[25]) == (2584, 610, 75025)
        assert s[5] % 25 == d[5] % 25 == 5
        for n in range(1, 65):
            assert (s[n] % 2 == 0) == (n % 3 == 0)
            assert (s[n] % 5 == 0) == (n % 5 == 0)
            if n % 2:
                assert (d[n] % 2 == 0) == (n % 3 == 0)
                assert (d[n] % 5 == 0) == (n % 5 == 0)
            for r in range(n, 65, n):
                assert s[r] % s[n] == 0
                if r % 2:
                    assert d[r] % d[n] == 0
        for y1 in (t + 1, -t):
            if not y1:
                continue
            prev, y = 0, y1
            for n in range(2, 65):
                prev, y = y, 1 - k * y - prev
                m = n // 2
                if n % 2:
                    assert y == d[n] * ((s[m + 1] + s[m]) * y1 - s[m])
                else:
                    assert y == s[m] * (s[m] - s[m - 1] - (s[m + 1] - s[m - 1]) * y1)
                residue = abs(y)
                assert residue
                for p in (2, 5):
                    while residue % p == 0:
                        residue //= p
                if residue == 1:
                    assert n == 2 or (n, y) == (5, 40)
    print("Lucas identities checked for t < 128 and indices through 64")


def check_controls():
    for x, sign, w, q, r in [(2, 1, 41, 11, 61), (14, -1, 2121, 71, 12601)]:
        n = quartic(x, sign)
        assert q * r == n and fmpz(q).is_prime() and fmpz(r).is_prime()
        assert exception(x, sign)
        assert check_order(n, 5 * x, [p for p, _ in powers(5 * x)], w) == (True, True)
    assert exception(25, 1) and ranges(25) == (False, True)
    for sign, modulus, period, values in [(1, 14401, 300, {472, 8787}), (-1, 61, 30, {20, 25})]:
        assert pow(5, period, modulus) == 1
        assert {pow(5, a, modulus) for a in (12, 62)} == values
        assert values.isdisjoint(exceptional_x(u, sign) % modulus for u in range(modulus))
    assert 5**2 % 600 == 25 and 5 * 25 % 600 == 125 and 5 * 125 % 600 == 25
    print("Both excluded composite witnesses and both pure-5 obstructions checked")


if __name__ == "__main__":
    check_controls()
    check_lucas()
    check_splits(1024)
    check_witnesses(4096)
