"""Independent ideal, moment, lower-block and signed-index controls."""

from collections import Counter
from functools import cache
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpull import indices, multiply, positive_pairs
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalslope import basis_rows, direct, evaluate, solve
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarymoment import slope, spread, transform


def factors(n):
    divisor = 2
    while divisor*divisor <= n:
        exponent = 0
        while n % divisor == 0:
            n //= divisor
            exponent += 1
        if exponent:
            yield divisor, exponent
        divisor += 1
    if n > 1:
        yield n, 1


def coordinates(p):
    labels = {}
    r, z = 1, 0
    for i in range(p):
        labels[z*pow(r, -1, p) % p] = i
        r, z = (r-6*z) % p, (z+r) % p
    assert len(labels) == p and (r % 2, z) == (1, 0)
    return labels


@cache
def split_pair(prime):
    if prime % 24 in (1, 7):
        for z in range(1, isqrt(prime//6)+1):
            r = isqrt(prime-6*z*z)
            if r*r+6*z*z == prime:
                return r, z
    elif prime % 24 in (5, 11):
        for b in range(1, isqrt(prime//3)+1, 2):
            a = isqrt((prime-3*b*b)//2)
            if 2*a*a+3*b*b == prime:
                return 3*b, -a
    else:
        return None
    raise AssertionError(prime)


def cyclic_product(left, right, p):
    value = 0
    for i in indices(left):
        value ^= right << i
    return (value & ((1 << p)-1)) ^ (value >> p)


def ideal_bits(n, p, labels, stats):
    result, order = 1, 0
    for prime, e in factors(n):
        pair = split_pair(prime)
        if pair is None:
            if e % 2:
                return 0, p
            stats["inert square"] += 1
            continue
        r, z = pair
        i = labels[z*pow(r, -1, p) % p]
        local = 0
        for a in range(e+1):
            local ^= 1 << ((2*a-e)*i % p)
        result = cyclic_product(result, local, p)
        stats["nonprincipal"] += prime % 24 in (5, 11)
        stats["split repeated"] += e > 1
        if e % 2:
            order += (((e+1) & -(e+1))-1)*gcd(i, p)
    return result, order


def check_ideal():
    stats = Counter()
    for p in (8, 16, 32, 64):
        labels = coordinates(p)
        c = (1 << 1) ^ (1 << (p-1))
        powers = [1]
        for _ in range(p//2):
            powers.append(cyclic_product(c, powers[-1], p))
        assert powers[-1] == 0
        for n in range(7, 8192, 24):
            actual, order = ideal_bits(n, p, labels, stats)
            truth = encoded = 0
            for r, z in positive_pairs(n, 1, 6):
                i = labels[z*pow(r, -1, p) % p]
                if i % 4 != 1:
                    i = -i % p
                k = i//4
                truth ^= (1 << i) ^ (1 << (p-i))
                for j in range(p//4):
                    if (k+j//2) & j == j:
                        encoded ^= powers[2*j+1]
            assert truth == actual == encoded
            assert bool(actual) == (order < p//2)
            if actual:
                # Recover the first C-degree by evaluating at x=1+t.
                translated = transform([(actual >> i) & 1 for i in range(p)])
                assert translated.index(1) == 2*order
            stats["rows"] += 1
            stats["zero"] += not actual
        h = p//4
        for k in range(h):
            for s in range(h):
                j = s+h
                low = int((k+j//2) & j == j)
                high = int((k+h+j//2) & j == j)
                diff = int((k+j//2) & s == s)
                assert low ^ high == diff
                stats["ignored shift"] += diff != int((k+s//2) & s == s)
                stats["child differences"] += 1
    print("Ideal", dict(stats))


def predicted(k, n):
    if k == n-1:
        return -1
    gap = n-1-k
    size = 1 << (gap.bit_length()-1)
    return spread(k % size)+2*((n//2)**2-size**2)//3


def low_blocks():
    basis = basis_rows((256**2-16)//48)
    stats = Counter()
    for p in (8, 16, 32, 64, 128, 256):
        n, cutoff = p//4, p*p//64
        rows = direct(p)
        polys = [solve(rows[slope(i, p)], (n*n-1)//3, basis) for i in range(n)]
        residual = [v & ((1 << cutoff)-1) for v in polys]
        assert residual[-1] == 0
        moments = transform(residual)
        for k, value in enumerate(moments):
            assert value.bit_length()-1 == predicted(k, n)
            stats["degrees"] += 1
        if p > 64:
            continue
        # Every odd mask has the same residual as its even partner minus slope three.
        current = top = 0
        delta = [sum(1 << k for k in range(n-1) if k & j == j) for j in range(n)]
        for step in range(1, 1 << n):
            j = (step & -step).bit_length()-1
            current ^= residual[j]
            top ^= delta[j]
            expected = predicted(top.bit_length()-1, n) if top else -1
            assert current.bit_length()-1 == expected
            stats["all masks"] += 1
            stats["kernel"] += not current
    print("Low", dict(stats))


def pooled_support():
    # Work in q^24. Exponents with exact 2-part J² can only come from Y^(J²).
    limit = 4095
    y = sum(1 << (i*i) for i in range(1, isqrt(limit)+1, 2))
    powers = [1]
    for _ in range(64):
        powers.append(multiply(powers[-1], y, limit))
    basis = basis_rows(85)
    stats = Counter()
    for p in (8, 16, 32, 64):
        j = p//8
        single = j*j
        polys = direct(p)
        entries = [solve(polys[slope(i, p)], (p*p-16)//48, basis) for i in range(2*j)]
        selector = sum(1 << i for i in range(single, limit+1, 2*single))
        for delay in (2*single, 6*single, 16*single):
            actual = high = 0
            for offset, flip in ((0, 0), (delay, 1), (4*delay, 5)):
                poly = 0
                for i in range(j):
                    poly ^= entries[i+j*((flip >> i) & 1)]
                assert poly.bit_length()-1 == single
                actual ^= evaluate(poly, powers) << offset
                high ^= powers[single] << offset
                stats["before"] += (powers[single] & (selector >> offset)).bit_count()
            assert (actual & selector) == (high & selector)
            stats["after"] += (actual & selector).bit_count()
            stats["pools"] += 1
            stats["other ones"] += (actual & ((1 << (limit+1))-1) & ~selector).bit_count()
    print("Support", dict(stats))


if __name__ == "__main__":
    check_ideal()
    low_blocks()
    pooled_support()
