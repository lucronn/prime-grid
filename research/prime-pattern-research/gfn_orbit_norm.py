"""Certify absence of rotated trinomial relations via a norm to the base field."""

from collections import Counter
from math import log2

from flint import fmpz
from gmpy2 import jacobi

from gfn_trinomial import insert


def primes(order, count):
    found = 0
    for p in range(2*order+1, 1 << 40, 2*order):
        if fmpz(p).is_prime():
            u = 2
            while jacobi(u, p) != -1:
                u += 1
            root = pow(u, (p-1)//order, p)
            assert pow(root, order//2, p) == p-1
            yield p, root
            found += 1
            if found == count:
                return
    raise ArithmeticError("prime progression exhausted")


def trace(a, exponent, p):
    # Maintain S_n, S_(n+1), a^n for X^2+X+a. The pair also works
    # when both roots coincide. Only the reduced exponent is needed.
    left, right, power = 2, -1, 1
    for bit in bin(exponent)[2:]:
        cross = (left*right+power) % p
        if bit == "0":
            left = (left*left-2*power) % p
            right = cross
            power = power*power % p
        else:
            left = cross
            right = (right*right-2*a*power) % p
            power = power*power*a % p
    return left


def check_products():
    counts = Counter()
    for order in (8, 16, 32, 64):
        for ratio in (1, 2, 4, 16):
            k = ratio*order
            for p, y in primes(order*k, 3):
                root = pow(y, k, p)
                rotation = pow(y, order, p)
                args = [y*pow(rotation, i, p) % p for i in range(k)]
                assert len(set(args)) == k
                for d in range(order):
                    a = pow(root, d, p)
                    value = 1
                    for z in args:
                        value = value*(1+z+a*z*z) % p
                    measured = trace(a, k % (p*p-1), p)
                    assert value == (1-root*measured+root*root) % p
                    counts["products"] += 1
                    counts["terms"] += k
                    counts["zero products"] += value == 0
                    counts["double roots in products"] += (4*a-1) % p == 0
    for p in (17, 41, 97, 193, 257, 641):
        for a in range(1, p):
            value, power = -1, a
            for k in range(65):
                test = trace(a, pow(2, k, p*p-1), p)
                assert test == value % p
                if (4*a-1) % p == 0:
                    assert test == 2*pow((p-1)//2, 1 << k, p) % p
                    counts["repeated"] += 1
                value = (value*value-2*power) % p
                power = power*power % p
                counts["doublings"] += 1
    print("Direct norm controls", dict(counts))


def rows(order, k, p, root):
    half = order//2
    exponent = pow(2, k, p*p-1)
    powers = [pow(root, i, p) for i in range(order)]
    sums = [trace(a, exponent, p) for a in powers]
    for h in range(1, half, 2):
        base = (powers[h]+powers[-h]) % p
        last = jacobi(sums[half]-base, p)
        if not last:
            yield None
            continue
        row = int(last < 0)
        for d in range(1, half):
            i = h*d % order
            bit = jacobi((base-sums[i])*(base-sums[-i]), p)
            if not bit:
                yield None
                break
            row = (row << 1) | int(bit < 0)
        else:
            yield row


def panel(order, k, pool, counts):
    linear, affine = {}, {}
    constant = 1 << (order//2)
    for used, (p, root) in enumerate(pool, 1):
        for row in rows(order, k, p, root):
            if row is None:
                counts["zeros"] += 1
                continue
            counts["accepted"] += 1
            insert(row, linear)
            insert(row | constant, affine)
            if len(affine) == order//2+1:
                assert len(linear) == order//2
                return used, p, True
    print("Deficient J k linear affine", order, k, len(linear), len(affine))
    return used, p, len(linear) == order//2


def main():
    check_products()
    totals = Counter()
    for j in range(3, 11):
        order = 1 << j
        if j <= 7:
            last = int(order*log2(18)/4-j)
            depths = range(j, last+1)
        else:
            depths = (j, j+2, j+4, 1000, 10**6, 8388584, 17489909)
        pool = list(primes(order, 16))
        counts = Counter()
        peak = 0
        for k in depths:
            used, p, full = panel(order, k, pool, counts)
            peak = max(peak, p)
            counts["panels"] += 1
            counts["full"] += full
            counts["prime panels"] += used
            if j > 7:
                print("J k primes peak full", order, k, used, p, int(full))
        totals.update(counts)
        print("J first last peak", order, depths[0], depths[-1], peak, dict(counts))
    print("All panels", dict(totals))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable norm assertions")
    main()
