"""Exact original-mark incidences, divisor splits and a simultaneous high-bin bound."""

from collections import Counter, defaultdict
from itertools import combinations
from math import gcd, isqrt, prod


def divisors(n):
    below = [u for u in range(1, isqrt(n)+1, 2) if n % u == 0]
    return below+[n//u for u in below[::-1] if u*u < n]


def valuation(n):
    return (n & -n).bit_length()-1


def gaps(j, a, lower):
    t = min(a, 2*j-3)
    delta = 3*j-2-lower
    b = min(t-2, (t-2*delta)//4)
    c = min(2*t-4, (t-1-delta)//2)
    return t, b, c


def verify_gap(j, y, k, x, counts):
    a = valuation(y)
    d = y-x
    t, b, c = gaps(j, a, y.bit_length()-1+j)
    m = abs(k)
    assert d*d+k == 2*y*d-(k*k << (2*j-2))
    if a != 2*j-3:
        assert valuation(d*d+k) == t+1
        counts["exact valuations"] += 1
    if t < 2:
        return
    for label, bits in (("all", b), ("square", c)):
        if label == "square" and (k > 0 or isqrt(m)**2 != m):
            continue
        if bits < 0:
            continue
        if a == 2*j-3:
            counts[label+" exception failures"] += m <= 1 << bits
        else:
            assert m > 1 << bits
            counts[label+" gap tests"] += 1
            counts[label+" relaxed failures"] += m <= 1 << (bits+2)


def incidence(j, y, k, x, counts):
    a = valuation(y)
    height = (y << j).bit_length()
    scale = 1 << (2*j-2)
    m, sign = abs(k), 1 if k > 0 else -1
    p = scale*m+sign
    d, e = y-x, y+x
    assert d*e == m*p and 0 < d < e
    assert (d*d+m*p) % (1 << (a+2)) == 1 << (a+1)
    left = gcd(d, m)
    right = m//left
    u, w = d//left, e//right
    assert u*w == p and gcd(m, p) == 1
    verify_gap(j, y, k, x, counts)
    if a >= 2 and j >= 3:
        assert k % 8 == 7
    if 2*j-2 >= a+1:
        for l, v, t in ((left, right, u), (right, left, w)):
            residue = l*t*t+sign*v
            assert residue % (1 << (a+1)) == 0
            assert scale*l*v*v < (4 << (height-j))*t
            if not residue:
                assert sign == -1 and t == 1 and l == v and a == 2*j-3
                counts["zero relation"] += 1
            threshold = (1 << (a+3*j)) < (t**3 << (height+4))
            if a != 2*j-3:
                assert threshold
                counts["split checks"] += 1
            elif not threshold:
                counts["omitted exception"] += 1
    return left, u


def packing(group, p, a, width):
    """Exponentiate the binary logarithmic distance to check it with exact integers."""
    low = min(group)
    assert max(group) < (low << width)
    modulus = 1 << (a+1)
    assert all((x-low) % modulus == 0 or (x+low) % modulus == 0 for x in group)
    factors = []
    for u, v in combinations(group, 2):
        common = gcd(u, v)
        distance = (u//common)*(v//common)
        assert (distance << width) > 1 << (2*a)
        factors.append(distance)
    count = len(group)
    assert prod(factors) <= p**(count*count//4)
    return len(factors)


def census():
    limit = 1024
    counts = Counter()
    for j in range(2, 11):
        scale = 1 << (2*j-2)
        bound = limit >> (j-1)
        by_product = defaultdict(set)
        groups = defaultdict(list)
        for k in range(-bound+1, bound, 2):
            m, sign = abs(k), 1 if k > 0 else -1
            p = scale*m+sign
            for l in divisors(m):
                for u in divisors(p):
                    d, e = l*u, (m//l)*(p//u)
                    if d >= e or d+e > 2*limit or (d+e) % 4:
                        continue
                    y, x = (d+e)//2, (e-d)//2
                    assert (k, x) not in by_product[y]
                    by_product[y].add((k, x))
                    assert incidence(j, y, k, x, counts) == (l, u)
                    groups[k, valuation(y), l].append(u)
        for (k, a, _), rows in groups.items():
            p = scale*abs(k)+(1 if k > 0 else -1)
            width = max(rows).bit_length()-min(rows).bit_length()+1
            counts["actual pairs"] += packing(rows, p, a, width)
        for y in range(2, limit+1, 2):
            norms = set()
            n = (y << j)**2+1
            for x in range(1, y, 2):
                other = n-(x << j)**2
                b = isqrt(other)
                if b*b == other:
                    if b % (2*scale) != 1:
                        b = -b
                    assert b % (2*scale) == 1
                    norms.add(((b-1)//(2*scale), x))
            direct = set()
            for k in range(-bound+1, bound, 2):
                square = y*y-scale*k*k-k
                if square > 0:
                    x = isqrt(square)
                    if x*x == square:
                        direct.add((k, x))
            assert direct == norms == by_product[y]
            positive = sum(k > 0 for k, _ in direct)
            counts["queries"] += 1
            counts["terms"] += len(direct)
            counts["nonzero"] += len(direct) % 2
            counts["omit positive"] += positive % 2
            counts["omit negative"] += (len(direct)-positive) % 2
            counts["full cancellation"] += bool(direct) and len(direct) % 2 == 0
    assert min(counts[key] for key in ("split checks", "omit positive", "omit negative",
                                       "actual pairs", "full cancellation")) > 0
    print("Original scalar", dict(counts))


def powers():
    counts = Counter()
    for n in (1, 2):
        for shift in range(1, 6):
            for odd in range(1, 16, 2):
                center = (odd << shift)**(1 << n)
                for j in range(2, valuation(center)):
                    y = center >> j
                    if y >> (j-1) > 4096:
                        continue
                    scale = 1 << (2*j-2)
                    counts["queries"] += 1
                    # For the range |1+2Ak| <= X, both endpoints are included.
                    lower = -((center+1)//(2*scale))
                    upper = (center-1)//(2*scale)
                    for k in range(lower | 1, upper+1, 2):
                        value = y*y-scale*k*k-k
                        if value > 0 and isqrt(value)**2 == value:
                            incidence(j, y, k, isqrt(value), counts)
                            counts["positive" if k > 0 else "negative"] += 1
    assert counts["positive"] + counts["negative"] > 0
    print("Power centers", dict(counts))


def exceptional():
    counts = Counter()
    for j in range(2, 15):
        for l in range(1, 32, 2):
            y = l**3 << (2*j-3)
            x, k = y-l, -l*l
            assert incidence(j, y, k, x, counts) == (l, 1)
            counts["constructed rows"] += 1
    assert counts["omitted exception"] > 0
    print("Exact exception", dict(counts))


def controls():
    counts = Counter()
    for p in (3**3*5**2*7*11*13, 3**4*5**3*7*11,
              3**4*5**4*7**2, 3**2*5*7*11*13*17):
        ds = divisors(p)
        for a in range(1, 9):
            modulus = 1 << (a+1)
            for width in (1, 2, 4, 8, 16, 32):
                groups = defaultdict(list)
                for d in ds:
                    signed = min(d % modulus, -d % modulus)
                    groups[signed, (d.bit_length()-1)//width].append(d)
                for group in groups.values():
                    counts["groups"] += 1
                    counts["pairs"] += packing(group, p, a, width)
                    counts["maximum"] = max(counts["maximum"], len(group))
                for u, v in combinations(ds, 2):
                    if max(u, v) < (min(u, v) << width):
                        common = gcd(u, v)
                        if ((u//common)*(v//common) << width) <= 1 << (2*a):
                            counts["unrestricted failures"] += 1
    assert counts["maximum"] >= 13 and counts["unrestricted failures"]
    for q in range(1, 13):
        k = 1 << q
        restricted = sum(len(divisors(m)) for m in range(1, k, 2) if m % 8 in (1, 7))
        assert restricted*80 <= k*(100+7*q)
        counts["restricted sums"] += 1
    print("Divisor controls", dict(counts))


def physical():
    h, height = 100_663_296, 166_596_420
    bottom, top = h//2, 55_532_139
    window = 1 << 19
    minimum = h-top
    distance = 2*minimum-window
    panels = (height+window-1)//window
    assert 78*distance > 42*height and panels == 318
    assert h+2*54_000_000-height-4 > 3*14_000_000
    assert 2*bottom-2 >= h-bottom+1 and h < 3*bottom-3
    exponent = height+1-2*bottom
    # For each m, only one sign can contribute. Bound log(2) by 7/10.
    assert 1+7*exponent//10 < 1 << 26
    assert 12*panels*4*(1 << 26) < 1 << window
    # Bound the very small m tail by one more K, then sum geometrically.
    assert 4*(12*(100+7*exponent)+80) < 3*80*(1 << 27)
    print("Physical distance, panels, H, h", distance, panels, height, h)
    for start in (bottom, 50_331_683, 54_000_000, top):
        bits = 27+height+1-2*start
        print("First bin, support exponent, fraction exponent", start, bits,
              bits-(height-h-3))
    print("Minimum split exponents", *((h+2*j-height-4)//3 for j in (54_000_000, top)))
    assert gaps(top, minimum, 166_096_403) == (minimum, 11_032_783, 22_315_572)
    print("Central gap exponents", *(gaps(j, h-j, 166_096_403)[1:] for j in (54_000_000, top)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    census()
    powers()
    exceptional()
    controls()
    physical()
