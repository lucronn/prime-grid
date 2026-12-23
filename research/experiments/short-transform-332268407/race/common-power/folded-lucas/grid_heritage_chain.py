"""Replay the fourth-root certificate for N = 1 + (2^h (2^s-1))^4."""
from math import gcd
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz

from grid_strip_holdout import small_primes


def supplied(n, s, h, z):
    y = pow(z, 1 << (h - 1), n)
    return pow(y, 1 << s, n) == (-y) % n and (y*y + y) % n != 0


def produce(n, s, h, base):
    # A_i = base^(2^(3h + i*s)). Use the two stored adjacent squares.
    u = pow(base, 1 << (3*h), n)
    v = pow(u, 1 << s, n)
    v2 = v*v % n
    w = pow(v2, 1 << (s - 1), n)
    w2 = w*w % n
    last = pow(w2, 1 << (s - 1), n)
    top = (last * v % n) * v2 % n
    bottom = (u * w % n) * w2 % n
    return top * pow(bottom, -1, n) % n


def fused(n, s, h, base):
    a = [pow(base, 1 << (4*h - 1), n)]
    squares = []
    fourths = []
    for _ in range(4):
        squares.append(a[-1]**2 % n)
        fourths.append(squares[-1]**2 % n)
        a.append(pow(fourths[-1], 1 << (s - 2), n))
    left = (a[4]*a[0] % n) * (squares[2]*fourths[2] % n) % n
    right = fourths[3]*fourths[1] % n
    if (left + right) % n:
        return False
    top = a[3]*a[1] % n * squares[1] % n
    bottom = a[0]*a[2] % n * squares[2] % n
    return (top + bottom) % n != 0


def controls():
    labels = 0
    primes = []
    attempts = positive = base_three = 0
    costs = []
    for s in (5, 13, 17, 61, 89, 521):
        p = (1 << s) - 1
        trace = 4
        for _ in range(s - 2):
            trace = (trace*trace - 2) % p
        assert trace == 0 and fmpz(p).is_prime()
        stop = 5 if s == 521 else min(49, s)
        for h in range(1, stop):
            n = (p << h)**4 + 1
            assert p**8 > n and s % 4 == 1
            labels += 1
            prime = bool(fmpz(n).is_prime())
            certified = False
            for a in (3, 5, 7):
                if gcd(a, n) != 1:
                    continue
                attempts += 1
                z = produce(n, s, h, a)
                assert z == pow(a, p**3 << (3*h), n)
                passed = supplied(n, s, h, z)
                assert passed == fused(n, s, h, a)
                assert passed == (pow(a, (n - 1)//2, n) == n - 1
                                  and pow(a, (n - 1)//p, n) != 1)
                if passed:
                    assert prime
                    assert pow(a, n - 1, n) == 1
                    assert gcd(pow(a, (n - 1)//p, n) - 1, n) == 1
                    positive += 1
                    base_three += int(a == 3)
                    certified = True
            assert certified == prime
            if certified:
                primes.append((s, h))
            if s in (61, 89):
                costs.append((n, s, h))
            if s == 5:
                assert not supplied(n, s, h, 0)
                assert not supplied(n, s, h, 1)
                assert not supplied(n, s, h, n - 1)
    print("Labels, seed checks, positive checks, base-three hits", labels, attempts, positive, base_three)
    print("Certified prime parameters", primes)
    for method in (fused, lambda n, s, h, a: pow(a, (n - 1)//2, n) == n - 1):
        times = []
        for _ in range(5):
            begin = process_time()
            result = [method(n, s, h, 3) for n, s, h in costs]
            times.append(process_time() - begin)
        print("Panel length, positives, median CPU seconds", len(costs), sum(result), median(times))


def exceptions():
    for f in range(3, 11):
        s = 4*f - 1
        h = 3*f + 1
        d = 1 << f
        size = ((1 << s) - 1) << h
        a = d * (d**4 - 1)
        b = d*d * size - a
        assert 0 < a <= b and (1 + a * size)*(1 + b * size) == 1 + size**4
    assert fmpz((1 << 19) - 1).is_prime()


def scale():
    s, h = 82_589_933, 458_270
    assert s % 4 == 1 and 1 <= h < s
    digits = arb(2).log() / arb(10).log()
    assert (4*(s+h) - 1) * digits > 100_000_000
    assert 4*(s+h) * digits < 100_000_001
    print("Producer squares, verifier squares, fused squares", 3*(h+s), h+s-1, 4*(h+s)-1)
    survive = [True] * 256
    primes = [r for r in small_primes(65536) if r % 8 == 1]
    for r in primes:
        value = pow(2, h, r) * (pow(2, s, r) - 1) % r
        for offset in range(len(survive)):
            if (pow(value, 4, r) + 1) % r == 0:
                survive[offset] = False
            value = (2*value) % r
    for j, ok in enumerate(survive):
        # Expand the five terms instead of advancing the base by doubling.
        def tested(r):
            return (1 + sum(c * pow(2, 4*(h+j) + k*s, r)
                            for k, c in enumerate((1, -4, 6, -4, 1)))) % r != 0
        assert ok == all(tested(r) for r in primes)
    print("Survivors through 65536, first h", sum(survive), h + survive.index(True))


if __name__ == "__main__":
    ctx.prec = 128
    ctx.threads = 1
    exceptions()
    controls()
    scale()
