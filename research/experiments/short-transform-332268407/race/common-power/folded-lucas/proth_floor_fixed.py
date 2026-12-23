"""Check a fixed-input Proth floor difference with approximate reciprocals."""
from collections import Counter
from math import isqrt, lcm


def prime(n):
    return n > 1 and all(n % j for j in range(2, isqrt(n) + 1))


def jacobi(a, n):
    sign = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        if a % 4 == n % 4 == 3:
            sign = -sign
        a, n = n % a, a
    return sign if n == 1 else 0


def jump(residue, numerator, denominator):
    return int(residue*numerator % denominator < numerator)


def direct_checks(power, n):
    checked = 0
    for denominator in (power - 2, power - 1, power):
        if denominator < 2*n:
            continue
        numerator = (denominator + n//2)//n
        upper = power*numerator//denominator
        lower = (power - 1)*numerator//denominator
        assert upper - lower == jump(power, numerator, denominator)
        assert upper - lower == int(denominator == power)
        checked += 1
    return checked


def check_family(m, base, multipliers, counts, extra):
    exponent = (1 << (m - 1))*lcm(*multipliers)
    counts["families"] += 1
    for h in multipliers:
        n = 1 + (h << m)
        wanted = prime(n)
        assert jump(pow(base, exponent, n) + 1, 1, n) == wanted
        counts["labels"] += 1
        counts["primes"] += wanted
        cap = 3*m - 1 if h == 1 else 2*m + h.bit_length() - 1
        # One reduction supplies all shorter binary precisions.
        residue = pow(base, exponent, 1 << (cap + 3)) + 1
        assert residue % (1 << (m + 1)) == 2
        for s in range(1, cap + 1):
            denominator = 1 << s
            for numerator in (denominator//n, (denominator + n//2)//n):
                assert jump(residue, numerator, denominator) == 0
                counts["zero jumps"] += 1
        for s in range(cap + 1, cap + 4):
            denominator = 1 << s
            numerator = (denominator + n//2)//n
            extra[wanted, jump(residue, numerator, denominator)] += 1
        if exponent < 3000:
            counts["direct checks"] += direct_checks(base**exponent + 1, n)


def reversal():
    power = 3**312 + 1
    denominator = 1 << 26
    for n in (17, 209):
        assert jacobi(3, n) == -1
        numerator = (denominator + n//2)//n
        exact = power//n - (power - 1)//n
        approximate = power*numerator//denominator - (power - 1)*numerator//denominator
        assert exact == int(prime(n)) and approximate == 1 - exact
        assert approximate == jump(power, numerator, denominator)
        print("n, A, FA mod D, exact, approximate", n, numerator,
              power*numerator % denominator, exact, approximate)


def main():
    counts, extra = Counter(), Counter()
    for m in range(2, 13):
        for base in range(3, 20, 2):
            multipliers = [h for h in range(1, min(1 << m, 128), 2)
                           if jacobi(base, 1 + (h << m)) == -1]
            if multipliers:
                check_family(m, base, multipliers, counts, extra)
    assert counts == {"families": 88, "labels": 1472, "primes": 397,
                      "zero jumps": 66940, "direct checks": 97}
    assert extra == {(False, 0): 3225, (True, 0): 1183, (True, 1): 8}
    print(dict(counts))
    print("Next three precisions (prime, jump)", dict(extra))
    reversal()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
