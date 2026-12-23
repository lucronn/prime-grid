"""Local classes, inverse Gram recovery and exact tiny-shell checks."""

from collections import Counter
from functools import cache
from itertools import accumulate
from math import gcd, isqrt

from quadratic_gaussian import norm_pairs, oriented
from quadratic_log import mobius
from quadratic_queries import LIVE, is_prime
from quadratic_section import signed_index
from quadratic_theta_block import theta


def det(matrix):
    (a, b), (c, d) = matrix
    return a*d-b*c


def adj(matrix):
    (a, b), (c, d) = matrix
    return ((d, -b), (-c, a))


def transpose(matrix):
    return tuple(zip(*matrix))


def product(left, right):
    (a, b), (c, d) = right
    return tuple((x*a+y*c, x*b+y*d) for x, y in left)


def divide(matrix, divisor):
    assert all(x % divisor == 0 for row in matrix for x in row)
    return tuple(tuple(x//divisor for x in row) for row in matrix)


def gram(matrix):
    return product(matrix, transpose(matrix))


def inverse_numerator(matrix, form):
    inverse = adj(matrix)
    return product(product(inverse, form), transpose(inverse))


def reduce_rows(basis, counts):
    """Gauss reduction, preserving orientation even at swaps."""
    while True:
        (a, b), (_, c) = gram(basis)
        first, second = basis
        if a > c:
            counts["swaps"] += 1
            basis = (second, tuple(-x for x in first))
        elif 2*abs(b) > a:
            counts["reductions"] += 1
            k = (b+a//2)//a
            basis = (first, tuple(y-k*x for x, y in zip(first, second)))
        else:
            return basis


def gaussian_gcd(first, second, counts):
    while second != (0, 0):
        a, b = first
        c, d = second
        norm = c*c+d*d
        r = (a*c+b*d+norm//2)//norm
        t = (b*c-a*d+norm//2)//norm
        first, second = second, (a-r*c+t*d, b-r*d-t*c)
        counts["Gaussian remainders"] += 1
    return first


def gram_basis(form, area, counts):
    """Find oriented integral rows for a primitive Gram of square determinant."""
    (a, b), (_, c) = form
    assert det(form) == area**2 and gcd(a, b, c) == 1
    k = 0
    if gcd(a, area) > 1:
        counts["shears"] += 1
        k = area//gcd(area, pow(a, area.bit_length(), area))
    g, h = a+2*k*b+k*k*c, b+k*c
    assert gcd(g, area) == 1 and g*c == h*h+area*area
    r, t = gaussian_gcd((g, 0), (h, area), counts)
    assert r*r+t*t == g
    x, y = (r*h+t*area)//g, (r*area-t*h)//g
    basis = ((r-k*x, -t-k*y), (x, y))
    assert det(basis) == area and gram(basis) == form
    return basis


def normalize(matrix):
    for _ in range(4):
        (u, v), (w, t) = matrix
        if u % 4 == 1 and v % 2 == 0:
            assert w % 4 == 3 and v % 4 == t % 4 == 2
            return matrix
        matrix = ((-v, u), (-t, w))
    raise AssertionError("Missing orientation")


def hermite(s):
    """All column lattices of index |s|, with requested determinant sign."""
    m = abs(s)
    for d in range(1, m+1):
        if m % d == 0:
            for b in range(d):
                yield ((d if s > 0 else -d, b), (0, m//d))


def local_residue(matrix, counts):
    """Return (x/A, y/A) mod m, or reject a nonprimitive or isotropic class."""
    m = abs(det(matrix))
    (a, b), (_, c) = matrix
    counts["all"] += 1
    if gcd(a, b, c) > 1:
        counts["nonprimitive"] += 1
        return None
    if gcd(m, a*a, b*b+2*c*c) > 1:
        counts["isotropic"] += 1
        return None
    for k in range(m):
        r, t = b+k*a, c
        norm = r*r+2*t*t
        if gcd(norm, m) == 1:
            scale = pow(norm, -1, m)
            counts["admissible"] += 1
            counts["mixed charts"] += gcd(r, m) > 1 and gcd(t, m) > 1
            return (r*r-2*t*t)*scale % m, -r*t*scale % m
    raise AssertionError("Missing local generator")


@cache
def classes(s):
    output = {}
    counts = Counter()
    for matrix in hermite(s):
        key = local_residue(matrix, counts)
        if key is not None:
            assert key not in output
            output[key] = matrix
    return output, counts


def summatory(limit):
    """Sum id_odd * (mu chi) by quotient intervals and a short prefix sieve."""
    cutoff = min(limit, 4*isqrt(limit))
    signs = mobius(cutoff)
    chi = (0, 1, 0, 1, 0, -1, 0, -1)
    prefix = list(accumulate(signs[k]*chi[k % 8] for k in range(cutoff+1)))
    partial = list(accumulate(chi))

    @cache
    def weighted_mu(n):
        if n <= cutoff:
            return prefix[n]
        value = 1
        left = 2
        while left <= n:
            q = n//left
            right = n//q
            weight = partial[right % 8]-partial[(left-1) % 8]
            if weight:
                value -= weight*weighted_mu(q)
            left = right+1
        return value

    total = raw = 0
    left = 1
    while left <= limit:
        q = limit//left
        right = limit//q
        square = ((q+1)//2)**2
        total += (weighted_mu(right)-weighted_mu(left-1))*square
        raw += ((right+1)//2-left//2)*square
        left = right+1
    return total, raw


def local_controls():
    counts = Counter()
    for m in range(1, 106, 2):
        rows, work = classes(m)
        counts.update(work)
        conic = {(x, y) for x in range(m) for y in range(m)
                 if (x*x+8*y*y-1) % m == 0}
        assert rows.keys() == conic
        assert summatory(m) == (counts["admissible"], counts["all"])
        for (x, y), matrix in rows.items():
            # Scale the unit conic lift to a solution modulo m².
            scale = 1-m*((x*x+8*y*y-1)//m)*pow(2, -1, m)
            x, y = scale*x, scale*y
            assert (x*x+8*y*y-1) % (m*m) == 0
            a = (1+x)*pow(2, -1, m*m) % (m*m)
            c = (1-x)*pow(4, -1, m*m) % (m*m)
            divide(inverse_numerator(matrix, ((a, -y), (-y, c))), m*m)
    print("Local HNF, conic and lifts", dict(counts))
    total, raw = summatory(2*LIVE-1)
    assert total == 166_937_251_745_571
    seconds = 233.276*86400
    print("Target raw, admissible, ns per class, TB/s per operand",
          raw, total, seconds*1e9/total, 166_096_422/8*total/seconds/1e12)


def recover(a, area, s, x, y, counts):
    x = x if x % 8 == 3 else -x
    y = y if y % 4 == 1 else -y
    m = abs(s)
    key = (x*pow(a, -1, m) % m, y*pow(a, -1, m) % m)
    matrix = classes(s)[0][key]
    form = (((a+x)//2, -y), (-y, (a-x)//4))
    assert det(form) == (area*s)**2
    inverse_form = divide(inverse_numerator(matrix, form), m*m)
    basis = gram_basis(inverse_form, area, counts)
    point = product(matrix, basis)
    assert gram(point) == form and det(point) == area*s
    basis = reduce_rows(basis, counts)
    small = divide(product(point, adj(basis)), area)
    assert det(small) == s
    assert all(3*r*r*area**2 <= 4*a*a and 3*t**4*area**2 <= 4*a*a for r, t in small)
    counts["shared norms"] += gcd(form[0][0], form[1][1]) > 1
    counts["imprimitive pairs"] += gcd(x, y) > 1
    counts["shared slope and area"] += gcd(m, area) > 1
    counts["negative slopes"] += s < 0
    return key, normalize(point)


def replay():
    counts = Counter()
    pairs = norm_pairs(511)
    for a in range(7, 512, 8):
        generated = oriented(a, pairs, Counter())
        for z in (8, 16, 24, 32, 40, 48):
            for m in range(1, isqrt((a*a-1)//2)//z+1, 2):
                if gcd(a, z*m) > 1:
                    counts["noncoprime slots"] += 1
                    continue
                s = 1+4*signed_index(m)
                counts["slots"] += 1
                counts.update(classes(s)[1])
                hits = Counter()
                seen = set()
                recovered = []
                for x, y in theta(a*a-2*(z*s)**2):
                    key, point = recover(a, z//2, s, x, y, counts)
                    hits[key] += 1
                    assert point not in seen
                    seen.add(point)
                    (u, v), (w, t) = point
                    recovered.append((abs(u*u+v*v-2*(w*w+t*t)), abs(u*w+v*t)))
                counts["points"] += len(recovered)
                counts["occupied"] += len(hits)
                counts["multiple"] += sum(n > 1 for n in hits.values())
                assert sorted(recovered) == sorted(generated[z*s])
    print("Tiny signed slots, with repeated class visits", dict(counts))


def line_characters():
    """Test the proposed square class of v1²+2v2² at a split wheel prime."""
    signs = []
    for a in (703, 1471, 4607):
        n = a*a-2*(56*7)**2
        assert is_prime(n) == (a != 703)
        current = []
        for x, _ in theta(n):
            x = x if x % 8 == 3 else -x
            pivot = (a+x)//2
            if pivot % 7 == 0:
                pivot = (a-x)//4
            assert pivot % 7
            current.append(1 if pow(a*pivot, 3, 7) == 1 else -1)
        signs.append(sorted(current))
    assert (4607-1471) % (64*49) == 0 and signs == [[-1, 1], [-1], [1]]
    print("Line characters at 7, composite and two locally matched primes", signs)


if __name__ == "__main__":
    local_controls()
    replay()
    line_characters()
