"""Exact signed Rader maps by joint evaluation and transposition."""

from collections import Counter
from functools import cache
from itertools import product
from math import gcd, lcm, prod
from random import Random

from flint import fmpz_mat, fmpz_poly, nmod_mat

from gfn_discovery_odd_fifteen import power
from gfn_discovery_smooth_maps import nodes_for, orders_for, phi
from gfn_discovery_smooth_square import generator
from gfn_discovery_smooth_twist import ODD, bank


GROUP = (3, 5, 7, 11, 13, 31)
FIELDS = bank(prod(GROUP), 2)[:14]
PARTS = ((5, 7, 13), (11, 31))
REDUCED = (5, 7)


def primes(n):
    return [p for p in ODD+(2,) if n % p == 0]


def discriminant(d):
    degree = phi(d)
    return d**degree//prod(p**(degree//(p-1)) for p in primes(d))


def modular(matrix, p):
    return nmod_mat([[int(x) % p for x in row] for row in matrix.tolist()], p)


@cache
def reductions(d):
    n = phi(d)
    divisor = fmpz_poly.cyclotomic(d)
    z = fmpz_poly([0, 1])
    return [[int(poly[j]) for j in range(n)] for poly in
            (z**i % divisor for i in range(max(d, 2*n-1)))]


@cache
def evaluation(n, degree):
    if n == 1:
        return fmpz_mat([[1]])
    rows = [[x**j for j in range(degree+1)] for x in nodes_for(n)]
    rows.append([0]*degree+[1])
    return fmpz_mat(rows)


def components(lengths, signs):
    """Enumerate simultaneous unit orbits on the roots of X^a = sign."""
    moduli = [2*a for a in lengths]
    seen = set()
    choices = [range(int(sign < 0), m, 2) for m, sign in zip(moduli, signs, strict=True)]
    for roots in product(*choices):
        if roots in seen:
            continue
        order = lcm(*(m//gcd(m, v) for v, m in zip(roots, moduli)))
        orbit = {tuple(u*v % m for v, m in zip(roots, moduli))
                 for u in range(order) if gcd(order, u) == 1}
        assert len(orbit) == phi(order) and seen.isdisjoint(orbit)
        seen.update(orbit)
        yield order, [v*order//m for v, m in zip(roots, moduli)]
    assert len(seen) == prod(lengths)


def maps(lengths, signs):
    exponents = tuple(product(*(range(a) for a in lengths)))
    project, joint, orders = [], [], []
    for d, weights in components(lengths, signs):
        table = reductions(d)
        indices = [sum(x*w for x, w in zip(row, weights)) % d for row in exponents]
        part = fmpz_mat([table[j] for j in indices]).transpose()
        rows = evaluation(phi(d), phi(d)-1)*part
        assert all(gcd(*row) == 1 for row in rows.tolist())
        project.extend(part.tolist())
        joint.extend(rows.tolist())
        orders.append(d)
    projection = fmpz_mat(project)
    size = prod(lengths)
    assert projection.det()**2*prod(map(discriminant, orders)) == size**size
    return projection, fmpz_mat(joint), orders


@cache
def moment_map(d, p):
    n = phi(d)
    interp = modular(evaluation(n, 2*n-2), p).transpose()
    powers = modular(fmpz_mat(reductions(d)[:2*n-1]), p)
    return interp.solve(powers)


def diagonal(projection, orders, kernel, p):
    """Find lambda with h(x*y) = sum lambda_i evaluation_i(x) evaluation_i(y)."""
    functional = modular(projection, p).transpose().solve(nmod_mat(len(kernel), 1, kernel, p))
    entries = functional.entries()
    result = []
    offset = 0
    for d in orders:
        n = phi(d)
        weights = nmod_mat(n, 1, entries[offset:offset+n], p)
        result.extend(int(x) for x in (moment_map(d, p)*weights).entries())
        offset += n
    assert offset == len(kernel)
    return result


@cache
def rader_order(length):
    base = next(b for b in range(2, length)
                if len({pow(b, j, length) for j in range(length-1)}) == length-1)
    return [pow(base, -j, length) for j in range((length-1)//2)]


@cache
def kernel_axis(length, sign, p):
    """Cosine after removing the all-ones DC contribution, or sine."""
    if sign == 0:
        return [1]
    root = generator(length, p)
    row = [power(root, i, p) for i in rader_order(length)]
    if sign == 1:
        return [(a-1) % p for a, _ in row]
    return [b for _, b in row]


def signed_table(lengths, signs):
    """Build independent multidimensional Hankel indices with signed wrap."""
    indices = list(product(*(range(a) for a in lengths)))
    table = []
    for x in indices:
        for y in indices:
            index, sign = 0, 1
            for i, j, m, epsilon in zip(x, y, lengths, signs, strict=True):
                index = index*m+(i+j) % m
                if i+j >= m:
                    sign *= epsilon
            table.append((sign, index))
    return table


def test_sectors(group, keep=False):
    totals = Counter()
    transforms = {}
    orders_seen = Counter()
    for signs in product((0, 1, -1), repeat=len(group)):
        lengths = tuple((q-1)//2 if sign else 1 for q, sign in zip(group, signs))
        projection, joint, orders = maps(lengths, signs)
        orders_seen.update(orders)
        table = signed_table(lengths, signs)
        size = prod(lengths)
        totals["sectors"] += 1
        for p in FIELDS:
            axes = [kernel_axis(q, sign, p) for q, sign in zip(group, signs)]
            kernel = [prod(x) % p for x in product(*axes)]
            coeffs = diagonal(projection, orders, kernel, p)
            matrix = modular(joint, p)
            scaled = nmod_mat([[int(x)*a % p for x in row]
                               for a, row in zip(coeffs, matrix.tolist(), strict=True)], p)
            actual = matrix.transpose()*scaled
            truth = nmod_mat(size, size, [sign*kernel[j] % p for sign, j in table], p)
            assert actual == truth
            scaled[0, 0] += 1
            assert matrix.transpose()*scaled != truth
            totals["matrices"] += 1
            totals["entries"] += size**2
            totals["zero weights"] += coeffs.count(0)
            if keep:
                transforms[p, signs] = actual
    assert orders_seen == orders_for(group)
    print("Axes and checks", group, dict(totals))
    return transforms


def axis_rows(length):
    """Row zero is the total, with paired differences and sums on the other rows."""
    order = rader_order(length)
    return {0: [[1]*length],
            1: [[int(i in (j, length-j)) for i in range(length)] for j in order],
            -1: [[int(i == j)-int(i == length-j) for i in range(length)] for j in order]}


def reduced(transforms):
    rng = Random(20261221985)
    a, b = REDUCED
    m = a*b
    positions = list(product(range(a), range(b)))
    inputs = [rng.randrange(-1000, 1001) for _ in range(m)]
    permuted = {(i % a, i % b): value for i, value in enumerate(inputs)}
    checked = damaged = missing_dc = 0
    for p in FIELDS:
        row = nmod_mat(m, 1, [permuted[pair] % p for pair in positions], p)
        outputs = {}
        for s, left in axis_rows(a).items():
            for t, right in axis_rows(b).items():
                rows = [[u[i]*v[j] % p for i, j in positions] for u, v in product(left, right)]
                values = transforms[p, (s, t)]*nmod_mat(rows, p)*row
                outputs[s, t] = [int(x) for x in values.entries()]
        root = generator(m, p)
        # The independently chosen length-a and length-b roots can differ by a unit.
        offsets = []
        for length in REDUCED:
            step = m//length
            offsets.append(next(step*k for k in range(1, length)
                                if power(root, step*k, p) == generator(length, p)))
        roots = [power(root, j, p) for j in range(m)]

        def channels(length, u):
            if u == 0:
                return [(0, 0, 1)]
            order = rader_order(length)
            sign = 1 if u in order else -1
            j = order.index(sign*u % length)
            # The transposed change of basis adds the total back to every cosine.
            return [(0, 0, 1), (1, j, 1), (-1, j, sign)]

        for u, v in positions:
            raw = [0, 0, 0]
            truncated = [0, 0, 0]
            for (s, i, c), (t, j, d) in product(channels(a, u), channels(b, v)):
                width = (b-1)//2 if t else 1
                degree = (s < 0)+(t < 0)
                term = c*d*outputs[s, t][i*width+j]
                raw[degree] += term
                if (u == 0 or s) and (v == 0 or t):
                    truncated[degree] += term
            f = (offsets[0]*u+offsets[1]*v) % m
            expected = tuple(sum(x*roots[f*i % m][j] for i, x in enumerate(inputs)) % p
                             for j in (0, 1))
            assert ((raw[0]-3*raw[2]) % p, raw[1] % p) == expected
            missing_dc += ((truncated[0]-3*truncated[2]) % p, truncated[1] % p) != expected
            damaged += (raw[0]+3*raw[2]) % p != expected[0]
            checked += 1
    assert damaged == (a-1)*(b-1)*len(FIELDS)
    assert missing_dc == (m-1)*len(FIELDS)
    print("Complete length, frequencies, changed mixed sine signs, dropped DC", m, checked,
          damaged, missing_dc)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable projection and transform checks")
    for length in ODD:
        for sign in (-1, 1):
            maps(((length-1)//2,), (sign,))
    for group in PARTS:
        test_sectors(group)
    reduced(test_sectors(REDUCED, keep=True))
