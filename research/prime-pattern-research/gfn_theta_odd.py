"""Odd Lambert blocks at a chosen index, including signed square controls."""

from collections import Counter
from math import isqrt

from gfn_theta_doubling import odd_divisors, valuation


def norm_comparison(limit):
    gaussian = [0] * (limit + 1)
    second = [0] * (limit + 1)
    lambert = bytearray(limit + 1)
    for d in range(1, limit + 1, 2):
        chi4 = 1 if d % 4 == 1 else -1
        chi8 = 1 if d % 8 in (1, 3) else -1
        for n in range(d, limit + 1, d):
            gaussian[n] += chi4
            second[n] += chi8
            lambert[n] ^= d % 8 in (3, 5)

    first = [0] * (limit + 1)
    other = [0] * (limit + 1)
    product = bytearray(limit + 1)
    squares = [x*x for x in range(1, isqrt(limit) + 1)]
    for a in squares:
        first[a] += 1
        other[a] += 1
        if 2*a <= limit:
            other[2*a] += 1
        for b in squares:
            if a+b <= limit:
                first[a+b] += 1
            if a+2*b <= limit:
                other[a+2*b] += 2
                if a % 2:
                    product[a+2*b] ^= 1
            if a % 2 and a+4*b <= limit:
                product[a+4*b] ^= 1
    assert first == gaussian and other == second
    for n in range(1, limit + 1):
        assert (gaussian[n]-second[n]) % 4 == 2*lambert[n]
        assert product[n] == (n % 2)*lambert[n]
        assert product[n] == lambert[n] ^ (0 if n % 2 else lambert[n//2])
    print("Norm and odd-derivative coefficients", limit, sum(product))


def odd_pair(n, depth):
    """Count positive odd pairs, with the second square scaled by 2^(depth+2)."""
    bit = 0
    for y in range(1, isqrt((n-1) >> (depth+2)) + 1, 2):
        value = n - ((y*y) << (depth+2))
        bit ^= isqrt(value)**2 == value
    return bit


def signed_count(n, a, index, counts):
    residue = 1 if index % 2 else 1+2*a
    count = 0
    for divisor in range(1, isqrt(n-1)+1):
        if n % divisor:
            continue
        for d in (divisor, -divisor):
            if d % (4*a) == residue:
                counts["positive fixed" if d > 0 else "negative fixed"] += 1
                count ^= 1
    return count


def independent_terms(a, index, counts):
    bit = 0
    n = 4*a*index+1
    bound = isqrt(index//a) + 1
    for k in range(-bound, bound+1):
        exponent = index-a*k*k-k
        if exponent <= 0 or exponent % 2 == 0:
            continue
        for positive in odd_divisors(exponent):
            if positive % (2*a) not in (1, 2*a-1):
                continue
            d = positive if positive % (2*a) == 1 else -positive
            m, e = (d-1)//(2*a), exponent//d
            t = k+e
            u, v = -e, k+t-2*m
            assert u % 2 and v % 2 and t % a == index % a
            assert u*v == (index-t)//a-t*t and -d*u > 0
            assert u-v+2*t == 2*m and v-u+2*t == 2*(2*t-m)
            assert (d*v > 0) == (u*v < 0)
            if u == -v:
                assert k == m and n % d == 0 and d*d < n
                counts["fixed"] += 1
            if u == v:
                assert m == t and (1+2*a*t)**2 + (2*a*u)**2 == n
                counts["swap"] += 1
            counts["direct terms"] += 1
            bit ^= 1
    return bit


def general(limit):
    counts = Counter()
    for r in range(2, 10):
        a = 1 << r
        odd = bytearray(limit+1)
        full = bytearray(limit+1)
        one_sign = bytearray(limit+1)
        for residue in (1, 2*a-1):
            for d in range(residue, limit+1, 2*a):
                for j in range(d, limit+1, d):
                    full[j] ^= 1
                for j in range(d, limit+1, 2*d):
                    odd[j] ^= 1
                    one_sign[j] ^= residue == 1
        bound = isqrt(limit//a) + 1
        powers = [a*k*k+k for k in range(-bound, bound+1)]
        for index in range(1, limit+1):
            n = 4*a*index+1
            exponents = [index-p for p in powers if p < index]
            bit = sum(odd[j] for j in exponents) % 2
            extra = signed_count(n, a, index, counts)
            assert bit == odd_pair(n, 2*r) ^ extra
            counts["rows"] += 1
            counts["skip divisor"] += extra
            counts["even included"] += bit != sum(full[j] for j in exponents) % 2
            counts["positive only"] += bit != sum(one_sign[j] for j in exponents) % 2
            if index <= 128:
                assert independent_terms(a, index, counts) == bit
                counts["direct rows"] += 1
            root = isqrt(n)
            if root*root == n and index % 2:
                signed = root if root % (2*a) == 1 else -root
                assert ((signed-1)//(2*a)) % 2
                counts["square +" if signed > 0 else "square -"] += 1

    assert all(counts[key] for key in (
        "fixed", "swap", "positive fixed", "negative fixed", "skip divisor",
        "even included", "positive only", "square +", "square -",
    ))
    print("Signed block", dict(counts))


def shallow_sum(x, depth, counts):
    a = 1 << depth
    index = x*x//(4*a)
    bound = isqrt(index//a)+1
    bit = 0
    for k in range(-bound, bound+1):
        residual = index-a*k*k-k
        if residual > 0:
            counts["k positions"] += 1
            for d in odd_divisors(residual):
                if d % a not in (1, a-1):
                    bit ^= 1
    return bit


def family():
    xs = {w << h for h in range(3, 11) for w in range(1, 32, 2)}
    xs.update(b*b for b in range(4, 129, 4))
    counts = Counter()
    for x in sorted(xs):
        n = x*x+1
        divisors = [d for d in range(1, x+1) if n % d == 0]
        # When the modulus divides n-1, the other divisors are inverse classes.
        total = 0
        for r in range(2, 2*valuation(x)-2):
            a = 1 << r
            extra = sum(d % (4*a) == 1+2*a for d in divisors) % 2
            low, high = odd_pair(n, r), odd_pair(n, 2*r)
            total ^= low ^ high ^ extra
            assert total == shallow_sum(x, r+1, counts)
            counts["rows"] += 1
            counts["divisor bit"] += extra
            if all(d % (4*a) == 1 for d in divisors):
                assert not extra
                counts["forced"] += 1
                counts["nonzero high"] += high
                counts["nonzero sum"] += total
    assert counts["divisor bit"] and counts["nonzero high"]
    print("Distinct X", len(xs), dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    norm_comparison(4096)
    general(2048)
    family()
