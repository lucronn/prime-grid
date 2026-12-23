"""Integer Eisenstein doubling and the first surviving binary moment."""

from collections import Counter, defaultdict
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor


def norm(a, b):
    return a*a - a*b + b*b


def orient(a, b, c, d):
    return (a, b, c, d) if a > 0 else (-a, -b, -c, -d)


def triple(a, b, c, d):
    p = a*c + b*d - (a*d + b*c)//2
    q = (a*d - b*c)//2
    r = (norm(c, d) - norm(a, b))//2
    return p, q, r


def label(p, q, r):
    return 2*r - p - 3*q


def direct(limit):
    bound = isqrt(4*limit//3)
    pairs = []
    for a in range(1, bound+1, 2):
        for b in range(-2*(bound//2), bound+1, 2):
            if norm(a, b) <= limit:
                pairs.append((a, b, norm(a, b)))
    shells = defaultdict(set)
    for a, b, left in pairs:
        for c, d, right in pairs:
            y = left + right
            if y > limit or y % 4 or y % 3 == 0:
                continue
            for sign in (-1, 1):
                row = (a, b, sign*c, sign*d)
                p, q, r = triple(*row)
                assert p*p + 3*q*q + r*r == (y//2)**2
                if label(p, q, r) % 4 == 1:
                    shells[y].add(row)
    return shells


def rotate(a, b, sign):
    return (-b, a-b) if sign == 1 else (b-a, -a)


def children(row, sign):
    a, b, c, d = row
    f, g = rotate(a, b, sign)
    h, i = rotate(c, d, -sign)
    return orient(f+h, g+i, h-f, i-g)


def parent(row):
    a, b, c, d = row
    f, g = (a-c)//2, (b-d)//2
    h, i = (a+c)//2, (b+d)//2
    sign = 1 if f % 2 == 0 else -1
    assert (f % 2, g % 2) != (h % 2, i % 2)
    return orient(*rotate(f, g, -sign), *rotate(h, i, sign)), sign


def branch(p, q, r, sign):
    return 2*r, sign*p-q, p+3*sign*q


def normalized(p, q, r, height):
    a, b = (0, -1) if height == 2 else (2, 1)
    assert (p-a) % 4 == (q-b) % 4 == (r-1) % 2 == 0
    return (p-a)//4, (q-b)//4, (r-1)//2


def moments(rows, height):
    # Lucas' formula applies to negative exponents too.
    indices = [[i for i in range(height) if i & n == i] for n in range(16)]
    terms = set()
    for (p, q, r), count in rows.items():
        if count % 2 == 0:
            continue
        u, v, w = normalized(p, q, r, height)
        for i in indices[u % 16]:
            for j in indices[v % 16]:
                for k in indices[w % 16]:
                    if i+j+k < height:
                        terms.symmetric_difference_update(((i, j, k),))
    return terms


def leading_step(terms, first=False):
    result = set()
    for i, j, k in terms:
        result.symmetric_difference_update(((k, i+j, 1),))
        if (i % 2 == 1) == first:
            result.symmetric_difference_update(((k, i+j+1, 0),))
    return result


def leading_cycle():
    checked = 0
    for i in range(10):
        for j in range(10-i):
            for k in range(10-i-j):
                terms = leading_step(leading_step({(i, j, k)}))
                expected = {(a, b+4, c) for a, b, c in terms}
                for _ in range(4):
                    terms = leading_step(terms)
                assert terms == expected
                checked += 1
    print("Leading cycle on monomials", checked)


def integer_checks(shells, series, lower, upper):
    stats = Counter()
    for y in range(lower, upper+1, 4):
        if y % 3 == 0:
            continue
        height = (y & -y).bit_length()-1
        m = y >> height
        triples = Counter(triple(*row) for row in shells[y])
        physical = Counter((label(*triple(*row))-1)//4 for row in shells[y])
        assert physical == coefficients(series, y)[0]
        expected = (0, 0, 1) if height == 2 else (1, height-3, 1)
        first = moments(triples, height)
        assert first == ({expected} if isqrt(m)**2 == m else set())
        stats["centers"] += 1
        stats["pairs"] += len(shells[y])
        stats["vanished"] += not first
        if height == 2:
            continue
        outputs = set()
        one = Counter()
        previous = Counter(triple(*row) for row in shells[y//2])
        assert leading_step(moments(previous, height-1), height == 3) == first
        for row in shells[y//2]:
            for sign in (-1, 1):
                child = children(row, sign)
                assert parent(child) == (row, sign)
                p, q, r = branch(*triple(*row), sign)
                assert triple(*child) == (p, q, r)
                assert label(p, q, r) % 4 == 1
                stats["wrong orientation"] += label(-p, -q, r) % 4 != 1
                if sign == 1:
                    one[(label(p, q, r)-1)//4] += 1
                outputs.add(child)
        assert outputs == shells[y]
        stats["one branch"] += sum((one[t] ^ physical[t]) & 1 for t in physical)
    assert min(stats.values()) > 0
    print("Integer range and controls", lower, upper, dict(stats))


def high_checks(shells, series):
    stats = Counter()
    for m in (1, 5, 7, 25):
        rows = [triple(*row) for row in shells[4*m]]
        for j in range(3, 14):
            y = m << j
            if y > 8192:
                break
            rows = [branch(*row, sign) for row in rows for sign in (-1, 1)]
            if y <= 256:
                continue
            direct = coefficients(series, y)[0]
            assert Counter((label(*row)-1)//4 for row in rows) == direct
            mask = 0
            for address, count in direct.items():
                if count % 2:
                    for degree in range(j):
                        if address & degree == degree:
                            mask ^= 1 << degree
            assert mask == (1 << (j-1) if isqrt(m)**2 == m else 0)
            stats["centers"] += 1
            stats["terms"] += len(rows)
            stats["equal"] += bool(mask)
    print("Higher centers and exact leading orders", dict(stats))


def reach():
    height, K, d = 55745323, 166490646, 111490646
    bits = K-25-2
    assert (1 << 25) < height-1 < (1 << 26)
    assert K < 1 << 28 and 28 < d-3 < bits
    assert height-2 > 70
    print("Minimum doubling depth, low mask bits, first possible start bit",
          height-2, bits, d-3)


if __name__ == "__main__":
    shells = direct(256)
    series = factor(4095)
    integer_checks(shells, series, 4, 64)
    integer_checks(shells, series, 68, 256)
    leading_cycle()
    high_checks(shells, series)
    reach()
