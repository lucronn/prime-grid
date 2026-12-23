"""Independent binary expansion of odd and even factors and both low offset bits."""

from collections import Counter
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear import universal, line

LIMIT = 4096
MASK = (1 << (LIMIT+1))-1


def multiply(left, right):
    result = 0
    while right:
        low = right & -right
        result ^= left << (low.bit_length()-1)
        right -= low
    return result & MASK


def power(poly, n):
    result = 1
    while n:
        if n & 1:
            result = multiply(result, poly)
        n //= 2
        if n:
            poly = multiply(poly, poly)
    return result


def proposed(scale, short=False):
    base = sum(1 << (scale*i*i) for i in range(1, isqrt(LIMIT//scale)+1, 2))
    d = power(base, 8)
    p = d
    term = d
    while term and not short:
        term = multiply(term, term)
        p ^= term
    if not short:
        assert p ^ multiply(p, p) == d
    p8 = power(p, 8)
    odd = {1: 1, 3: d, 5: p8, 7: power(p, 4) ^ power(d, 3) ^ multiply(d, p8)}
    even = {0: 1, 2: d, 4: power(d, 4), 6: multiply(d, p ^ p8)}
    return ({j: multiply(power(base, 3), value) for j, value in odd.items()},
            {j: multiply(base, value) for j, value in even.items()})


def dickson(maximum, cap):
    seq = [0, 2]
    for _ in range(2, maximum+1):
        seq.append(((seq[-1] << 1) ^ seq[-2]) & ((1 << cap)-1))
    return seq


def periods():
    stats = Counter()
    for k in range(2, 8):
        cap = 1 << k
        seq = dickson(6*cap, cap)
        basis = {}
        for i in range(1, 2*cap, 2):
            assert seq[i] == seq[2*cap-i] == seq[2*cap+i] == seq[4*cap+i]
            stats["class checks"] += 1
            if i < cap:
                value = seq[i]
                while value and value.bit_length() in basis:
                    value ^= basis[value.bit_length()]
                assert value.bit_length() == i+1
                basis[value.bit_length()] = value
        assert len(basis) == cap//2
    print("Periods", dict(stats))


def direct(scale):
    seq = dickson(LIMIT, 8)
    raw = [0]*8
    for b in range(1, isqrt(LIMIT//scale)+1, 2):
        for a in range(isqrt((LIMIT//scale-b*b)//2)+1):
            exponent = scale*(2*a*a+b*b)
            poly = seq[a*b] if a else 1
            for j in range(8):
                if poly & (1 << j):
                    raw[j] ^= 1 << exponent
    return raw


def join(first, second, cube=True):
    result = [0]*8
    for i, a in first.items():
        for j, b in second.items():
            if i+j >= 8:
                continue
            product = multiply(a, b)
            for k in range(j+1 if cube else 1):
                if k & j == k and i+j+2*k < 8:
                    result[i+j+2*k] ^= product
    return result


def ternary():
    # Use the two ordinary square series in place of the recursive expansion.
    f = sum(1 << (n*n) for n in range(1, 65, 2))
    g = sum(1 << (3*n*n) for n in range(1, 37, 2))
    def squares(multiplier):
        return sum(1 << (scale*i*i) for scale in (8*multiplier, 16*multiplier)
                   for i in range(1, isqrt(LIMIT//scale)+1))
    p, q = power(squares(1), 2), power(squares(3), 2)
    a, b = multiply(f, power(g, 2)), multiply(power(f, 4), g)
    third = multiply(a, p)
    fourth = multiply(a ^ b, p) ^ multiply(power(f, 8), power(g, 5)) ^ multiply(power(f, 4), power(g, 9))
    u = power(g, 3)
    v = power(f, 9) ^ multiply(f, power(g, 8))
    w = multiply(u, q)
    z = multiply(u ^ v, q) ^ power(f, 9) ^ multiply(power(f, 8), u)
    return {7: (a, b, third, fourth), 1: (u, u ^ v, v ^ w, v ^ w ^ z)}


def check():
    stats = Counter()
    for scale in (1, 3):
        odd, even = proposed(scale)
        short = dict()
        for group in proposed(scale, True):
            short.update(group)
        for j, value in enumerate(direct(scale)):
            predicted = (odd if j % 2 else even)[j]
            difference = predicted ^ value
            if difference:
                print("First mismatch", scale, j, (difference & -difference).bit_length()-1, difference.bit_count())
            stats["disagreements"] += difference.bit_count()
            stats["short errors"] += (short[j] ^ value).bit_count()
            stats["factor bits"] += LIMIT+1
    odd, even = proposed(1)
    third_odd, third_even = proposed(3)
    products = {}
    for phase, a, b in ((3, odd, third_even), (1, even, third_odd)):
        products[phase] = join(a, b)
        wrong = join(a, b, False)
        stats["missing cube"] += sum((x ^ y).bit_count() for x, y in zip(products[phase], wrong))
    for residue, formulas in ternary().items():
        for h in range(residue, LIMIT//2, 8):
            for j, formula in zip((1, 3, 5, 7), formulas):
                got = (products[h % 4][j] >> (2*h)) & 1
                stats["ternary errors"] += got != (formula >> h) & 1
                stats["ternary checks"] += 1
    terms = universal(1024)
    for w in range(1, 513, 2):
        ref = Counter()
        for offset, count in line(terms, w, stats, False).items():
            if offset > 0:
                ref[min(offset % 16, -offset % 16)] += count
        z1, z3, z5, z7 = [(products[w % 4][j] >> (2*w)) & 1 for j in (1, 3, 5, 7)]
        for i, value in enumerate((z1 ^ z3 ^ z7, z3 ^ z5 ^ z7, z5 ^ z7, z7)):
            stats["physical classes"] += 1
            stats["class errors"] += value != ref[2*i+1] % 2
    print("Binary kernels", dict(stats))
    assert stats["disagreements"] == stats["class errors"] == stats["ternary errors"] == 0


if __name__ == "__main__":
    periods()
    check()
