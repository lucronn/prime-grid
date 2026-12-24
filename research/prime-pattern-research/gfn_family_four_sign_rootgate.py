"""A necessary test using sparse rotations of the signed quadratic radix."""

from flint import fmpz

from gfn_family_four_sign_host import LABELS
from gfn_family_four_sign_units import grid, power, sign_action, unit


def small_panel():
    counts = [0, 0, 0, 0]
    m = 8
    for x in range(2, 33, 2):
        for y in range(1, 13):
            for generator in power.components(x, y, m):
                p = generator[2]
                prime = bool(fmpz(p).is_prime())
                parity = int(p % 3 == 2)
                target = pow(3, (p-1)//(8*m), p)
                a, b = 1, 0
                found = False
                for j in range(8*m):
                    if j % 2 == parity and power.agrees((a, b), generator, target):
                        found = True
                    a, b = x*a+2*y*b, y*a+x*b
                euler = pow(3, (p-1)//2, p) == (p-1 if parity else 1)
                assert not prime or found
                assert not found or euler
                for i, flag in enumerate((True, prime, found, euler)):
                    counts[i] += flag
    print("Small inputs, primes, rotation passes, Euler passes", *counts)


def unpack(digits, a, b):
    norm = a*a-2*b*b
    carry = [(z+norm//2)//norm for z in sign_action(digits, a, -b)]
    return [d-v+t for d, v, t in zip(digits, sign_action(carry, a, b),
                                       power.shift(carry, 1), strict=True)]


def accepts(sparse, templates, parity):
    occupied = [i for i, v in enumerate(sparse) if v]
    if len(occupied) not in (1, 3):
        return False
    for i in occupied:
        for template in templates[parity::2]:
            rotated = power.shift(template, i) if i else template
            if sparse == rotated or sparse == [-v for v in rotated]:
                return True
    return False


def sparse_panel():
    n = 16
    count = 0
    for x, y, k, _ in LABELS:
        a, b = grid.eighth(x, y)
        for sign in (-1, 1):
            u, v = unit(k, inverse=True)
            templates = []
            for _ in range(8):
                templates.append(sign_action([1]+[0]*(n-1), u, sign*v))
                u, v = x*u+2*y*v, y*u+x*v
            for j in range(16*n):
                carry = [(i+j) % 3-1 for i in range(n)]
                expected = power.shift(templates[j % 8], (j//8) % n) if (j//8) % n else templates[j % 8]
                if j >= 8*n:
                    expected = [-v for v in expected]
                digits = [t+v-w for t, v, w in zip(expected, sign_action(carry, a, sign*b),
                                                    power.shift(carry, 1), strict=True)]
                assert max(map(abs, digits)) < 2**162
                sparse = unpack(digits, a, sign*b)
                assert sparse == expected and accepts(sparse, templates, j % 2)
                assert not accepts(sparse, templates, 1-j % 2)
                digits[(j+1) % n] += 1
                assert not accepts(unpack(digits, a, sign*b), templates, j % 2)
                count += 1
    print("Sparse recoveries, wrong parity, damaged digits", count, count, count)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with checks enabled")
    small_panel()
    sparse_panel()
