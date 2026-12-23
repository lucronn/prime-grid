"""Evaluate signed circle parities on one power-of-two abscissa class at a time."""

from collections import Counter
from math import comb, isqrt

from flint import fmpz_mat, fmpz_poly


def valuation(x):
    assert x
    return (x & -x).bit_length()-1


def odd_coordinate(n, bits):
    """Use the unique square root with sign 1 mod 4, to the specified precision."""
    assert n % 8 == 1 and bits >= 2
    b = 1
    for i in range(3, bits+1):
        if (n-b*b) >> i & 1:
            b += 1 << (i-1)
    assert (b*b-n) % (2 << bits) == 0
    return b


def newton_root(n, bits):
    """Solve u+2u²=(n−1)/8 for b=1+4u in the integer residue ring."""
    assert n % 8 == 1
    right = (n-1)//8
    u, width = 0, 0
    while width < bits-2:
        width = min(bits-2, 2*width+1)
        modulus = 1 << width
        u = (u-(u+2*u*u-right)*pow(1+4*u, -1, modulus)) % modulus
    b = 1+4*u
    assert (b*b-n) % (2 << bits) == 0
    return b


def factorial_power(k):
    return k-k.bit_count()


def bonus(m):
    return sum(factorial_power(i) for i in range(1, 2*m+1))-m*m


def sample_bound(x, m, r):
    d = 2*m+1
    valuation_det = r*m*d+bonus(m)
    return 1 << (2*valuation_det) > (d**d << (m*d))*x**(2*m*(m+1))


def samples(n, a, r, m, controls=False):
    d = 2*m+1
    expected = r*m*d+bonus(m)
    precision = 2*m*r+factorial_power(2*m)

    def row(t, bits):
        y = a+(t << r)
        b = newton_root(n-y*y, bits)
        entries = [1]
        for j in range(m):
            entries.extend((y**(j+1), y**j*b))
        return entries

    def lattice(bits):
        values = fmpz_mat([row(t, bits) for t in range(d)])
        modulus = 1 << bits
        block = []
        for i, entries in enumerate(values.transpose().tolist()):
            identity = [int(i == j) for j in range(d)]
            block.append(entries+identity)
            block.append([modulus*v for v in identity]+[0]*d)
        hnf = fmpz_mat(block).hnf().tolist()
        assert all(not any(v[:d]) for v in hnf[d:])
        result = fmpz_mat([v[d:] for v in hnf[d:]])
        assert result.det() == 1 << (d*bits-expected)
        return result

    basis = lattice(precision)
    extended = expected+1
    matrix = fmpz_mat([row(t, extended) for t in range(d)])
    assert valuation(int(matrix.det())) == expected
    later = (-1, -d, -(1 << 12), d, 2*d, d+(1 << 10))
    extra = fmpz_mat([row(t, precision) for t in later])
    checked = basis*extra.transpose()
    assert all(int(x) % (1 << precision) == 0 for x in checked.entries())
    if controls:
        lattice(extended)
        # Drop the last sample. A cofactor vector in the nullspace of
        # the first d-1 rows can fail at the final input.
        rows = matrix.tolist()
        cofactors = [(-1)**j*int(fmpz_mat([v[:j]+v[j+1:] for v in rows[:-1]]).det())
                     for j in range(d)]
        value = sum(c*x for c, x in zip(cofactors, rows[-1]))
        assert value % (1 << extended) != 0
        assert all(not sum(c*x for c, x in zip(cofactors, v)) for v in rows[:-1])
    return basis, precision


def kernel(matrix, powers):
    """Impose one linear congruence on the preceding row lattice at each step."""
    width = len(matrix[0])
    rows = [[int(i == j) for j in range(width)] for i in range(width)]
    for values, exponent in zip(matrix, powers, strict=True):
        modulus = 1 << exponent
        residual = [sum(x*y for x, y in zip(row, values)) % modulus for row in rows]
        if not any(residual):
            continue
        pivot = min((valuation(x), i) for i, x in enumerate(residual) if x)[1]
        shift = valuation(residual[pivot])
        step = modulus >> shift
        inverse = pow(residual[pivot] >> shift, -1, step)
        for i, row in enumerate(rows):
            if i != pivot and residual[i]:
                k = ((residual[i] >> shift)*inverse) % step
                rows[i] = [x-k*y for x, y in zip(row, rows[pivot])]
        rows[pivot] = [x*step for x in rows[pivot]]
    basis = fmpz_mat(rows).hnf()
    for values, exponent in zip(matrix, powers, strict=True):
        assert all(sum(x*y for x, y in zip(row, values)) % (1 << exponent) == 0
                   for row in basis.tolist())
    return basis


def taylor(n, a, r, m):
    size = 2*m
    bits = size*(r-1)
    modulus = 1 << bits
    b = odd_coordinate(n-a*a, bits)
    inverse = pow(b, -1, modulus)
    # b(t)=b+2d(t), with b d + d² = -a t - t² for a(t)=a+2t.
    d = [0]
    for j in range(1, size):
        right = -a*(j == 1)-(j == 2)
        d.append(((right-sum(d[k]*d[j-k] for k in range(1, j)))*inverse) % modulus)
    b_series = [b]+[2*x for x in d[1:]]
    matrix = [[] for _ in range(size)]
    for j in range(size):
        value = sum(b_series[i]*b_series[j-i] for i in range(j+1))
        assert (value-((n-a*a)*(j == 0)-4*a*(j == 1)-4*(j == 2))) % modulus == 0
        matrix[j].append(int(j == 0))
        for k in range(1, m+1):
            power = comb(k, j)*(2**j)*a**(k-j) if j <= k else 0
            product = sum(comb(k-1, i)*2**i*a**(k-1-i)*b_series[j-i]
                          for i in range(min(j, k-1)+1))
            matrix[j].extend((power % modulus, product % modulus))
    for index in (-1, 0, 1, 3):
        t = index << (r-1)
        z = sum(c*t**j for j, c in enumerate(b_series))
        assert (z*z+(a+2*t)**2-n) % modulus == 0 and z % 4 == 1
    powers = [(size-j)*(r-1) for j in range(size)]
    basis = kernel(matrix, powers)
    assert 0 < basis.det() <= 1 << sum(powers)
    return basis, bits


def eliminant(x, a, r, m, build):
    n = x*x+1
    basis, bits = build(n, a, r, m)
    weights = [x**((i+1)//2) for i in range(2*m+1)]
    weighted = fmpz_mat([[w*c for w, c in zip(weights, row)] for row in basis.tolist()])
    reduced, transform = weighted.lll(transform=True, gram="exact")
    row = [int(c) for c in (transform*basis).tolist()[0]]
    assert reduced.tolist()[0] == [w*c for w, c in zip(weights, row)]
    assert 0 < sum(map(abs, reduced.tolist()[0])) < 1 << bits
    p = fmpz_poly([row[0]]+row[1::2])
    q = fmpz_poly(row[2::2])
    result = p*p+fmpz_poly([-n, 0, 1])*q*q
    assert result and result.degree() <= 2*m
    return result


def sufficient(x, m, r):
    d = 2*m+1
    return 1 << (2*m*d*(r-1)) > (d**d << (m*d))*x**(2*m*(m+1))


def direct(x):
    n = x*x+1
    return [a for a in range(2, x, 2) if isqrt(n-a*a)**2 == n-a*a]


def parity(points):
    mask = 0
    colors = 0
    for a in points:
        mask ^= 1 << valuation(a)
        colors ^= 1 << (valuation(a) % 2)
    return mask, colors, len(points) % 2


def count(x, step, m, counts, build=taylor, rule=sufficient):
    n = x*x+1
    d = 2*m+1
    r = 3
    while not rule(x, m, r):
        r += 1
    stride = 1 << r
    truth = direct(x)
    assert all(a % step == 0 for a in truth)
    found = []
    for a in range(0, stride, step):
        poly = eliminant(x, a, r, m, build)
        counts["classes"] += 1
        for value, _ in poly.roots():
            y = int(value)
            if not (0 < y < x):
                continue
            on_circle = isqrt(n-y*y)**2 == n-y*y
            matches = y % stride == a
            counts["missed residue check"] += on_circle and not matches
            counts["missed square check"] += matches and not on_circle
            if on_circle and matches:
                found.append(y)
    assert sorted(found) == truth and parity(found) == parity(truth)
    counts["rows"] += 1
    counts["interior"] += len(truth)
    counts["empty"] += not truth
    counts["direct positions"] += x//2-1
    for level in range(2, r+1):
        bins = Counter(a % (1 << level) for a in truth+[x])
        if max(bins.values()) >= d:
            assert 1 << (2*level*m*d) <= d**d*n**(m*(m+1))
            counts["overfull"] += 1
        counts["occupancy checks"] += 1


def panels(build=taylor, rule=sufficient):
    squares = {b*b for b in range(8, 33, 4)}
    fourths = {b**4 for b in (4, 8)} - squares
    extras = {48, 80, 112, 144, 176, 208}
    for m in (1, 2):
        counts = Counter()
        for panel in (squares, fourths, extras):
            for x in sorted(panel):
                count(x, 4 if panel == extras else 8, m, counts, build, rule)
        print(build.__name__, m, dict(counts))
        assert counts["empty"] and counts["interior"]
        if m == 1:
            assert counts["overfull"]
        assert counts["missed residue check"] or counts["missed square check"]


def physical():
    h = 100_663_296
    height = 333_192_839
    for m in (1, 2, 3, 4, 8, 16, 64, 1024):
        d = 2*m+1
        bound = (d**d).bit_length() + m*d + height*m*(m+1)
        r = 1+(bound+2*m*d-1)//(2*m*d)
        assert (r-2)*2*m*d < bound <= (r-1)*2*m*d
        if m == 2:
            assert r < h
        adjusted = bound-2*bonus(m)
        second = (adjusted+2*m*d-1)//(2*m*d)
        assert (second-1)*2*m*d < adjusted <= second*2*m*d
        print("Degree, Taylor r, sample r, sample class count exponent", m, r, second, second-3)


def extra_checks():
    cases = 0
    for m in range(1, 11):
        for r in (3, 5, 13):
            for a in (0, (1 << r)-4):
                samples(256**2+1, a, r, m, controls=True)
                cases += 1
    print("Two-precision checks", cases)
    x, a = 32, 4
    assert a not in direct(x)
    poly = fmpz_poly([-a, 1])**2
    assert poly(a) == 0 and a % 64 == a
    assert 64 > x+a


def cover_checks():
    pairs = panels_checked = 0
    for x in (32, 48, 256, 4096):
        for k, start in ((3, 0), (5, 16)):
            inputs = [start+(i << k) for i in range(32)]
            roots = [newton_root(x*x+1-y*y, 18) for y in inputs]
            for i, a in enumerate(inputs):
                for j, b in enumerate(inputs[:i]):
                    delta = roots[i]-roots[j]
                    assert delta == 0 or valuation(delta) > valuation(a-b)
                    pairs += 1
            for bits in range(1, 9):
                size = 1 << bits
                # An integral center attains the maximal truncated layers.
                levels = [k+bits]+[k+valuation(i) for i in range(1, size)]
                levels.sort(reverse=True)
                total = 0
                for count, level in enumerate(levels, 1):
                    total += level
                    cap = k*count+sum(min(count, size >> j) for j in range(1, bits+1))
                    assert total == cap
                    assert 1 << max(0, total-(k+1)*count) <= (size**count)//(count**count)
                    panels_checked += 1
    x_floor = 166_096_403
    for k in (3, 55_532_140):
        exponent = (1+x_floor)//2-k-1
        assert 100_663_296-k-11 > exponent
        print("Low bits and strict cover exponent", k, exponent)
    print("Dyadic pairs, layer caps", pairs, panels_checked)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    physical()
    panels()
    panels(samples, sample_bound)
    extra_checks()
    cover_checks()
