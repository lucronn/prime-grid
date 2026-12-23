"""Euler tests on companions of scaled grid candidates."""

from math import gcd, isqrt, prod

from flint import ctx, fmpz


def trial_prime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n)+1))


def witness(m, a, common, u, factors, order):
    width = 1 << m
    y = width * common**2
    assert m % 2 and a % 6 == 5 and common % a == 0 and gcd(common, 6) == 1
    assert common**2 // a < width and abs(u) < width
    assert abs(u) in {3**t for t in range(1, 17)}
    n = y // a + u
    assert len(factors) > 1 and prod(factors) == n and all(map(trial_prime, factors))
    sign = int(fmpz(3).jacobi(n))
    raw = pow(3, (n-1)//2, n)
    assert pow(3, (y + a*(u-1))//2, n) == pow(raw, a, n) == sign % n
    twist = sign * raw % n
    assert a % order == 0 and pow(twist, order, n) == 1
    assert order == 1 or (trial_prime(order) and twist != 1)
    print("N, original prime, sign, ordinary residue, twist order",
          n, trial_prime(n-u+1), sign, raw, order)


def restrictions(n, a, u, sign, twist):
    if sign == -1:
        for p, _ in fmpz(n).factor():
            assert p % 3 == 1 and fmpz(2*a).jacobi(p) == 1
    if twist == 1:
        return
    order = next(d for d in range(2, a+1) if a % d == 0 and pow(twist, d, n) == 1)
    for ell, _ in fmpz(order).factor():
        if (u-1) % ell:
            factor = gcd(pow(twist, order // int(ell), n) - 1, n)
            assert 1 < factor < n


def scaled():
    tested = primes = ordinary = extra = 0
    base = fmpz(3)
    for m in range(3, 16, 2):
        width = 1 << m
        shifts = [sign * 3**t for t in range(1, 17) if 3**t < width for sign in (1, -1)]
        for z in range(1, isqrt((width-1)//5) + 1):
            if gcd(z, 6) != 1:
                continue
            for a in range(5, (width-1)//(z*z) + 1, 6):
                y = width * (a*z)**2
                for u in shifts:
                    n = y // a + u
                    sign = int(base.jacobi(n))
                    assert n % 3 == 1 and sign == (1 if u % 4 == 1 else -1)
                    raw = pow(3, (n-1)//2, n)
                    weighted = pow(3, (y + a*(u-1))//2, n)
                    assert weighted == pow(raw, a, n)
                    tested += 1
                    if fmpz(n).is_prime():
                        primes += 1
                        assert raw == weighted == sign % n
                    elif weighted == sign % n:
                        ordinary += raw == sign % n
                        extra += raw != sign % n
                        restrictions(n, a, u, sign, sign*raw % n)
    assert (tested, primes, ordinary, extra) == (136_460, 21_976, 6, 19)
    print("Tuples, prime, ordinary and additional composite passes", tested, primes, ordinary, extra)


if __name__ == "__main__":
    ctx.threads = 1
    witness(13, 5, 5, 81, [7, 11, 13, 41], 1)
    witness(9, 5, 25, -27, [7, 13, 19, 37], 1)
    witness(9, 287, 287, 243, [103, 1429], 7)
    witness(13, 17, 221, 6561, [577, 40801], 17)
    witness(17, 1469, 1469, -2187, [7, 11, 11, 31, 7333], 13)
    scaled()
