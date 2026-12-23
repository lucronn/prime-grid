"""Binary lifting along a single line in each hyperbolic band of a prime panel."""

from collections import Counter
from itertools import product
from math import gcd, isqrt

from gfn_theta_line_lift_price import BITS, DAY, HALF, K, LOG_H, PANEL, TARIFF, YEAR
from gfn_theta_line_rays import segment, simple_root


def order(n):
    assert n
    return (n & -n).bit_length()-1


def square_classes(delta, bits):
    """Represent binary square roots by at most two classes at reduced precision."""
    if delta == 0:
        return [0], 1 << ((bits+1)//2)
    v = order(delta)
    if v % 2:
        return [], 1
    odd = delta >> v
    n = bits-v
    if (odd-1) % (1 << min(n, 3)):
        return [], 1
    half = v//2
    if n <= 2:
        return [1 << half], 1 << (half+1)
    rhs = (odd-1)//8
    z = simple_root(2, 1, -rhs, rhs % 2, 2, n-3) if n > 3 else 0
    value = (1+4*z) << half
    return [value, -value], 1 << (n-1+half)


def short_indices(a, b, c, bits, length):
    """Solve a z² + b z + c = 0 mod 2^bits in [0,length) on a short segment."""
    assert a and length >= 1 and length*length <= 1 << (bits-order(a))
    common = order(a | b | c)
    a, b, c = a >> common, b >> common, c >> common
    bits -= common
    if bits == 0:
        return [0]
    if b % 2:
        roots = [simple_root(a, b, c, r, 2, bits) for r in (0, 1)
                 if (a*r*r+b*r+c) % 2 == 0]
    elif a % 2 == 0:
        return []
    else:
        delta = ((b//2)**2-a*c) % (1 << bits)
        square, period = square_classes(delta, bits)
        if not square:
            return []
        assert period >= length
        inv = pow(a, -1, period)
        roots = [((root-b//2)*inv) % period for root in square]
    return sorted(z for z in roots if z < length)


def polynomial_controls():
    sizes = Counter()
    for a, b, c in product(range(1, 16, 2), range(16), range(16)):
        for shift in (0, 2, 4):
            roots = short_indices(a << shift, b << shift, c << shift, 4+shift, 4)
            assert roots == [z for z in range(4) if (a*z*z+b*z+c) % 16 == 0]
            sizes[len(roots)] += 1
    for bits in (6, 9, 12, 15):
        length = 1 << (bits//2)
        for a, b, r in product((-5, 1, 2, 3, 4), range(-3, 6), (0, 1, length-1)):
            stop = length >> ((order(a)+1)//2)
            for c in (-a*r*r-b*r, 1, -1, 4, 0):
                roots = short_indices(a, b, c, bits, stop)
                assert roots == [z for z in range(stop) if (a*z*z+b*z+c) % (1 << bits) == 0]
                sizes[len(roots)] += 1
    assert [z for z in range(16) if z*z % 16 == 0] == [0, 4, 8, 12]
    print("Polynomial controls by number of roots", sizes)


def bands(log_l, step):
    for i in range(0, log_l, step):
        start = 1 << i
        width = (1 << min(i+step, log_l))-start
        height = ((1 << (2*log_l))-1)//start
        yield start, width, height


def lifted(d, J, j, D, log_l, step, stats):
    C = 1 << j
    inv = pow(d, -1, J*C)
    e = inv % J
    slope = -e*e % C
    for start, width, height in bands(log_l, step):
        stats["boxes"] += 1
        intercept = (inv//J+slope*(start-1)) % C
        row = segment(slope, intercept, C, width, height)
        literal = [(x, pow(d+J*x, -1, J*C)//J) for x in range(start, start+width)]
        literal = [(x, y) for x, y in literal if 1 <= y <= height]
        if not row:
            assert not literal
            continue
        x, y, u, v, length = row
        x += start-1
        assert literal == [(x+z*u, y+z*v) for z in range(length)]
        stats["rows"] += 1
        stats["multi"] += length > 1
        A, B = d+J*x, e+J*y
        if length == 1:
            indices = [0] if (A*B-1) % (J*C << D) == 0 else []
        else:
            assert order(u) == order(v)
            stats["even step"] += u % 2 == 0
            a, b, c = (J//C)*u*v, (A*v+B*u)//C, (A*B-1)//(J*C)
            assert b*C == A*v+B*u and c*J*C == A*B-1
            indices = short_indices(a, b, c, D, length)
        brute = [z for z in range(length) if ((A+J*u*z)*(B+J*v*z)-1) % (J*C << D) == 0]
        assert indices == brute and len(indices) <= 2
        stats["possible"] += len(indices)
        for z in indices:
            yield A+J*u*z, B+J*v*z


def panel(j, log_l, step, odd, starts, full):
    J, D = odd << j, 2*log_l
    assert 4*max(starts) <= odd
    stats = Counter()
    expected = []
    for w, k in product(starts, (1, 4)):
        H = J*w << (j+D)
        assert H % 3 == 1
        n = 1+H*k
        pairs = [(w, k, a, n//a) for a in range(3, isqrt(n)+1, 2) if n % a == 0]
        assert (1+sum(gcd(a, b) == 1 for _, _, a, b in pairs)) % 2 == int(not pairs)
        expected.extend(pairs)
    if full:
        residues = range(1, J, 2)
    else:
        residues = set(range(1, J, 2*(J//1500)+2))
        residues.update(a % J for w, k, a, b in expected)
    got = []
    for d in residues:
        if gcd(d, J) != 1:
            continue
        stats["residues"] += 1
        candidates = list(lifted(d, J, j, D, log_l, step, stats))
        for w in starts:
            H = J*w << (j+D)
            if d > 1 and gcd(d, w) == 1:
                b = pow(d, -1, H)
                k = (d*b-1)//H
                if d < b and k in (1, 4):
                    got.append((w, k, d, b))
                    stats["outer"] += 1
            for a, b in candidates:
                k, rem = divmod(a*b-1, H)
                if a < b and not rem and k in (1, 4):
                    got.append((w, k, a, b))
                    stats["central"] += 1
    assert sorted(got) == sorted(expected)
    print("Panel", j, log_l, step, odd, starts, stats)


def prices():
    for drop, j, t, step in ((38_000_000, 78_999_968, 155_000_032, 2_950_000),
                             (39_000_000, 78_000_080, 156_000_112, 52),
                             (39_000_000, 78_025_000, 156_025_032, 24_970)):
        h, log_l = HALF-drop, drop+12
        assert K < 1 << 24 and j > 2*log_l+step+2 and t-j >= 2*log_l
        gap = h-j-(96_987_712-48_402_918)
        starts = LOG_H-h-1-t-48_402_919-26-3-1
        assert gap >= 48 and starts > 666639 and 2*(j+t) > BITS
        count = (log_l+step-1)//step
        proof = (2*BITS-j-t)*2*TARIFF
        remaining = YEAR-75*DAY-2*proof
        print("h, gap, W bits, bands, proof sec, left, marginal", h, gap, starts, count,
              round(proof, 5), round(remaining, 5), round(remaining/(PANEL-1), 9))
        print("Direct quotas in years",
              [round((75*DAY+(n+1)*proof)/YEAR, 6) for n in (5054419, 5105474)])


if __name__ == "__main__":
    prices()
    polynomial_controls()
    panel(8, 2, 1, 7, (1,), True)
    panel(10, 3, 1, 7, (1,), True)
    panel(13, 4, 2, 31, (1, 7), False)
