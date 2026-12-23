"""Residue-theta calculation of the supplied prime's local neighbor operators."""

from collections import defaultdict
from itertools import product
from math import isqrt
from pathlib import Path
from subprocess import check_output, run as execute
from tempfile import TemporaryDirectory
from time import process_time

from quadratic_line_radius_strip_singular_grid_cmspinoddneighbor import (
    act, neighbors, pair, physical, signed,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddskip import (
    action, consecutive, evaluate, reduce_poly, relation,
)


def sturm_check():
    def eisenstein(n):
        return sum(d for d in range(1, n+1) if n % d == 0 and d % 5)

    counts = [0]*7
    for a, c, b, d in product(range(-3, 4), range(-1, 2), range(-3, 4), range(-1, 2)):
        if (b-d) % 2:
            continue
        n = a*a + 5*c*c + (b*b+5*d*d)//2
        if n <= 6:
            counts[n] += 1
    predicted = [1] + [sum(w*eisenstein(n//m) for m, w in ((1, 2), (2, -4), (4, 8))
                           if n % m == 0) for n in range(1, 7)]
    assert counts == predicted
    print("Sturm coefficients", counts)


def binary_theta(p, q, weights, reverse):
    """Bit j represents exponent 8q*j + r, with r fixed by the residue pair."""
    stride = 4*q
    step = 2*stride
    target = 2*p
    u, v = weights
    first = [0]*stride
    second = [[] for _ in range(stride)]
    bound = isqrt(target//u)
    for x in range(-bound, bound+1):
        exponent = target-u*x*x if reverse else u*x*x
        first[x % stride] ^= 1 << (exponent//step)
    bound = isqrt(target//v)
    for y in range(-bound, bound+1):
        second[y % stride].append(v*y*y//step)
    words = {}
    for i, j in product(range(stride), repeat=2):
        if reverse and (i-j) % 2:
            continue
        key = min(i, -i % stride), min(j, -j % stride)
        if key not in words:
            bits = 0
            if reverse:
                borrow = (target-u*i*i) % step < v*j*j % step
                for h in second[j]:
                    bits ^= first[i] >> (h+borrow)
                residue = (target-u*i*i-v*j*j) % step
            else:
                carry = u*i*i % step + v*j*j % step >= step
                for h in second[j]:
                    bits ^= first[i] << (h+carry)
                residue = (u*i*i+v*j*j) % step
            words[key] = residue, bits
        residue, bits = words[key]
        if bits:
            yield i, j, residue, bits


def histogram(p, q):
    """Parity of normalized quaternion residue classes, quotienting global sign."""
    right = defaultdict(list)
    for b, d, r, bits in binary_theta(p, q, (1, 5), True):
        right[r].append((b, d, bits))
    odd = set()
    for a, c, r, bits in binary_theta(p, q, (2, 10), False):
        if (a % q, c % q) > (-a % q, -c % q):
            continue
        for b, d, other in right[r]:
            if not (bits & other).bit_count() % 2:
                continue
            if a % q == c % q == 0 and (b % q, d % q) > (-b % q, -d % q):
                continue
            key = (a % q, c % q, b % q, d % q, (c+(b+d)//2) % 2)
            if key in odd:
                odd.remove(key)
            else:
                odd.add(key)
    # At least two nonzero coordinates per representation, hence 4 | r(p).
    assert len(odd) % 2 == 0
    return odd


def matrix(key, p, q, align):
    a, c, b, d, delta = key
    half = (q+1)//2
    rows = (
        (a*a+5*c*c-(b*b+5*d*d)*half, 5*c*d-a*b, 5*(b*c+a*d)),
        (10*c*d+2*a*b, a*a-5*c*c+(-b*b+5*d*d)*half, 5*b*d-10*a*c),
        (2*b*c-2*a*d, b*d+2*a*c, a*a-5*c*c+(b*b-5*d*d)*half),
    )
    inv = pow(p, -1, q)
    sign = -1 if align and delta else 1
    return tuple((x*inv % q, y*sign*inv % q, z*sign*inv % q) for x, y, z in rows)


def local_shell(q):
    index = {}
    points = []
    for v in product(range(q), repeat=3):
        z, x, w = v
        if (2*z*z+x*x+5*w*w-2) % q or v in index:
            continue
        index[v] = index[tuple(-t % q for t in v)] = len(points)
        points.append(v)
    return points, index


def operator(hist, p, q, points, index, align=True):
    rows = [0]*len(points)
    for key in hist:
        (a, b, c), (d, e, f), (g, h, k) = matrix(key, p, q, align)
        for i, (z, x, w) in enumerate(points):
            out = (a*z+b*x+c*w) % q, (d*z+e*x+f*w) % q, (g*z+h*x+k*w) % q
            rows[i] ^= 1 << index[out]
    return rows


def reference(p, q, index):
    rows = [None]*(len(index)//2)
    inv = pow(signed(p), -1, q)
    for v in product(range(q), repeat=3):
        if (pair(v, v)-2) % q:
            continue
        i = index[tuple(t % q for t in physical(v))]
        if rows[i] is not None:
            continue
        rows[i] = 0
        for m in neighbors(p, 1):
            rows[i] ^= 1 << index[tuple(t*inv % q for t in physical(act(m, v)))]
    return rows


def multiply(a, b, modulus=None):
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
    return result if modulus is None else reduce_poly(result, modulus)


def divide(a, b):
    quotient = 0
    while a.bit_length() >= b.bit_length():
        k = a.bit_length()-b.bit_length()
        quotient ^= 1 << k
        a ^= b << k
    assert a == 0
    return quotient


def full_relation(rows):
    """LCM of the annihilators on every unit vector of the antipodal module."""
    result = 1
    for i in range(len(rows)):
        poly, _ = relation(rows, 1 << i)
        u, v = result, poly
        while v:
            u, v = v, reduce_poly(u, v)
        result = multiply(result, divide(poly, u))
    return result


def check_orders(poly):
    product_poly = 1 << 5
    for factor, multiplicity, order, primes in (
        (0x3, 2, 3, (3,)), (0xb, 1, 9, (3,)), (0x67, 1, 65, (5, 13)),
    ):
        degree = factor.bit_length()-1
        assert all(reduce_poly(factor, x) for x in range(2, 1 << (degree//2+1)))
        assert consecutive(order, factor) == (0, 1)
        assert all(consecutive(order//r, factor)[0] for r in primes)
        for _ in range(multiplicity):
            product_poly = multiply(product_poly, factor)
    assert product_poly == poly
    for n in (4680, 9360, 599040, 1141920, 1146600):
        a, b = consecutive(n, poly)
        assert reduce_poly(a << 1, poly) == 0
        assert (a ^ b == 1) == (n % 9360 == 0)


def transfer_power(n, modulus):
    """Independent binary powering of the recurrence matrix on (F_1,F_0)."""
    def compose(a, b):
        return [[multiply(a[i][0], b[0][j], modulus) ^ multiply(a[i][1], b[1][j], modulus)
                 for j in range(2)] for i in range(2)]

    power = [[2, 1], [1, 0]]
    result = [[1, 0], [0, 1]]
    while n:
        if n & 1:
            result = compose(result, power)
        power = compose(power, power)
        n >>= 1
    return tuple(multiply(row[0], 3, modulus) ^ row[1] for row in result)


def probe(rows, state):
    poly, chain = relation(rows, state)
    # Verify the relation and independence using low pivots instead of high.
    assert action(rows, chain[-1]) == evaluate(poly, chain)
    pivots = {}
    for vector in chain:
        while vector:
            low = vector & -vector
            if low not in pivots:
                pivots[low] = vector
                break
            vector ^= pivots[low]
        assert vector
    results = []
    for exponent in (1 << 20, 1150000):
        a, b = consecutive(exponent, poly)
        curr, prev = transfer_power(exponent-1, poly)
        assert curr == a ^ b and prev ^ curr == reduce_poly(a << 1, poly)
        mismatch = evaluate(a ^ b, chain) ^ state
        struck = evaluate(reduce_poly(a << 1, poly), chain)
        results.append((2*mismatch.bit_count(), 2*struck.bit_count()))
    return poly, results


def lattice_order(q):
    return [v for v in product(range(q), repeat=3)
            if (pair(v, v)-2) % q == 0 and v < tuple(-i % q for i in v)]


def direct_positions(q, slot, p):
    points = lattice_order(q)
    index = {v: j for j, v in enumerate(points)}
    inv = pow(p, -1, q)
    for m in neighbors(p, 1):
        u = tuple(z*inv % q for z in act(m, points[slot]))
        yield index[min(u, tuple(-i % q for i in u))]


def joint_row(p=1048589, ordinal=1, controls=False):
    """One lattice-order row on the 28 by 136 product, independently signed."""
    with TemporaryDirectory() as work:
        binary = Path(work)/"joint"
        source = Path(__file__).with_suffix(".c")
        execute(["clang", "-O3", "-std=c11", "-Wall", "-Wextra", "-o", binary, source],
                check=True)

        def get_row(prime):
            count, packed = check_output([binary, str(prime), str(ordinal)]).split()
            result = int(packed, 16)
            assert result.bit_length() <= 28*136 and result.bit_count() % 2 == 0
            return int(count), result

        if controls:
            for small in (3, 11, 13, 19, 23, 29, 31):
                expected = 0
                first = direct_positions(7, ordinal//136, small)
                second = direct_positions(17, ordinal % 136, small)
                for u, v in zip(first, second, strict=True):
                    expected ^= 1 << (136*u+v)
                assert get_row(small) == (small+1, expected)
        count, result = get_row(p)
        if controls:
            for q, slot in ((7, ordinal//136), (17, ordinal % 136)):
                points, index = local_shell(q)
                order = [index[tuple(t % q for t in physical(v))] for v in lattice_order(q)]
                rows = operator(histogram(p, q), p, q, points, index)
                expected = sum((rows[order[slot]] >> i & 1) << j for j, i in enumerate(order))
                marginal = 0
                for i in range(28):
                    line = (result >> (136*i)) & ((1 << 136)-1)
                    marginal ^= line if q == 17 else (line.bit_count() % 2) << i
                assert marginal == expected
                print("Marginal", q, slot, marginal.bit_count(), hex(marginal))
            print("Joint", p, ordinal, count, result.bit_count())
        return result


def run():
    sturm_check()
    target = 1048589
    assert all(target % n for n in range(2, isqrt(target)+1))
    for primes in ((3, 11, 13, 19), (23, 29, 31), (target,)):
        for q in (7, 17):
            points, index = local_shell(q)
            state = sum(1 << i for i, (_, x, _) in enumerate(points) if (2-x*x) % q)
            for p in primes:
                start = process_time()
                hist = histogram(p, q)
                split = process_time()
                rows = operator(hist, p, q, points, index)
                changed = None
                if p != target:
                    assert rows == reference(p, q, index)
                    wrong = operator(hist, p, q, points, index, False)
                    changed = sum((a ^ b).bit_count() for a, b in zip(rows, wrong))
                poly, results = probe(rows, state)
                print(p, q, len(index), len(hist), changed, hex(poly), results,
                      "theta, rest CPU", round(split-start, 5), round(process_time()-split, 5))
                if p == target:
                    if q == 17:
                        check_orders(poly)
                    full = full_relation(rows)
                    assert not reduce_poly(full, poly)
                    print("Full local", q, hex(full))
    joint_row(controls=True)


if __name__ == "__main__":
    run()
