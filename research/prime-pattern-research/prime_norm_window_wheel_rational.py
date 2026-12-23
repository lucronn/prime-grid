"""Joint rational square tests and two discrete interpolation bounds."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import comb, factorial, isqrt, prod


def power_pair(c, value, degree):
    """A(value), B(value) from the even and odd parts of (c - s)^order."""
    order = 2*degree + 1
    a, b = 0, 0
    for k in range(degree, -1, -1):
        power = c**(order-2*k-1)
        a = value*a + power*c*comb(order, 2*k)
        b = value*b + power*comb(order, 2*k+1)
    return a, b


def check_pair(c, value, degree, a, b):
    u, v = 1, 0
    order = 2*degree+1
    for _ in range(order):
        u, v = c*u+value*v, u+c*v
    assert (a, b) == (u, v)
    assert b > 0 and a*a-value*b*b == (c*c-value)**order


def close_root(a, b, value, scale):
    """The signed difference from sqrt(value) is strictly below 1/scale."""
    return (scale*a-b)**2 < value*(scale*b)**2 < (scale*a+b)**2


def taylor(corner, value, size):
    scale = 256*size
    root = Fraction(isqrt(scale*scale*corner), scale)
    delta = Fraction(value-corner, corner)
    term = total = Fraction(1)
    for k in range(1, 48):
        term *= delta*Fraction(3-2*k, 2*k)
        total += term
    return root*total


def chart_indices(size, chart):
    step, offset, bound = ((18, -2, size//2), (12, 3, 3*size//4))[chart]
    return range(-((bound+offset)//step), (bound-offset)//step+1)


def radicand(label, chart, index):
    if chart == 0:
        return label - 2*(18*index-2)**2
    return (label - (12*index+3)**2)//2


def distance_pair(label, chart, index, left, c, value, degree, drop_mixed=False):
    """Reduce the d-th power of the squared distance using s² = value."""
    scale, offset = ((18, -2), (12, 3))[chart]
    normal, free = ((1, 2), (2, 1))[chart]
    w, w0 = scale*index+offset, scale*left+offset
    constant = label+normal*c*c+free*w0*w0
    if not drop_mixed:
        constant -= 2*free*w*w0
        assert constant == normal*(value+c*c)+free*(w-w0)**2
    slope = 2*normal*c
    a, b = 1, 0
    for _ in range(degree):
        a, b = constant*a+slope*value*b, constant*b+slope*a
    assert b > 0 and a*a-value*b*b == (constant**2-value*slope**2)**degree
    return a, b


def decode(chart, index, root):
    if chart == 0:
        m, n = root, 18*index-2
    else:
        m, n = 12*index+3, root
    if (m-3) % 12 or (n+2) % 18:
        return None
    return (m-3)//12, (n+2)//18


def direct_sites(size, labels):
    sites = defaultdict(set)
    axis = range(-size//8, size//8)
    keys = set(labels)
    for x in axis:
        base = 72*(2*x*x+x)+17
        for z in axis:
            label = base+72*(9*z*z-2*z)
            if label in keys:
                sites[label].add((x, z))
    for label in keys:
        chi = (0, 1, 0, 1, 0, -1, 0, -1)
        count = 0
        for d in range(1, isqrt(label)+1):
            if label % d == 0:
                count += chi[d % 8]
                if d*d < label:
                    count += chi[(label//d) % 8]
        assert count == 2*len(sites[label])
    return sites


def check_charts(size, stats):
    square = size*size
    first = 17+144*((square-17+143)//144)
    starts = [first+144*offset for offset in (0, 1, 11)]
    if size == 2048:
        starts.append(1455**2+2*1024**2)
    panels = [[start+432*i for i in range(8)] for start in starts]
    labels = sorted(set(label for panel in panels for label in panel))
    assert all(square <= label < 1.05*square and label % 144 == 17 for label in labels)
    truth = direct_sites(size, labels)
    actual = defaultdict(list)
    for chart in (0, 1):
        indices = chart_indices(size, chart)
        step, offset, limit = ((18, -2, size//2), (12, 3, 3*size//4))[chart]
        assert list(indices) == [j for j in range(-size, size+1)
                                 if abs(step*j+offset) <= limit]
        # Test the polynomial control on narrower packets at both panel extremes.
        for left in range(indices.start, indices.stop, size//256):
            corner = radicand(square+1, chart, left)
            right = min(indices.stop, left+size//256)-1
            for label in (labels[0], labels[-1]):
                value = radicand(label, chart, right)
                result = taylor(corner, value, size)
                assert close_root(result.numerator, result.denominator, value, 64*size)
                stats["Taylor tests"] += 1
        width = size//128
        for left in range(indices.start, indices.stop, width):
            c = isqrt(radicand(square+1, chart, left))
            stats["packets"] += 1
            for index in range(left, min(indices.stop, left+width)):
                for label in labels:
                    value = radicand(label, chart, index)
                    assert square < 8*value < 16*square
                    a, b = power_pair(c, value, 8)
                    check_pair(c, value, 8, a, b)
                    assert close_root(a, b, value, 64*size)
                    k = (2*a+b)//(2*b)
                    passed = 8*size*abs(a-k*b) <= b
                    exact = isqrt(value)**2 == value
                    assert passed == exact
                    stats["root tests"] += 1
                    u, v = distance_pair(label, chart, index, left, c, value, 12)
                    assert close_root(u, v, value, 64*size)
                    nearest = (2*u+v)//(2*v)
                    assert (8*size*abs(u-nearest*v) <= v) == exact
                    stats["distance tests"] += 1
                    if exact:
                        u, v = distance_pair(label, chart, index, left, c, value, 12, True)
                        stats["lost mixed term"] += 8*size*abs(u-k*v) > v
                    low_a, low_b = power_pair(c, value, 0)
                    low_k = (2*low_a+low_b)//(2*low_b)
                    low_pass = 8*size*abs(low_a-low_k*low_b) <= low_b
                    stats["order one errors"] += low_pass != exact
                    stats["floor misses"] += exact and a//b != k
                    if not passed:
                        continue
                    assert k*k == value
                    for signed in (-k, k):
                        site = decode(chart, index, signed)
                        if site is None:
                            stats["bad residue"] += 1
                            continue
                        if chart == 1 and 2*k <= size:
                            stats["overlap"] += 1
                            stats["tie"] += 2*k == size
                            continue
                        x, z = site
                        assert max(2*x*x+x, 9*z*z-2*z)*32 < square
                        actual[label].append(site)
                        stats["negative roots"] += signed < 0
                        stats["sites"] += 1
    for label in labels:
        assert len(actual[label]) == len(truth[label])
        assert set(actual[label]) == truth[label]
        stats["labels"] += 1
    for panel in panels:
        for lo in range(len(panel)):
            for hi in range(lo+1, len(panel)+1):
                ranked = [(i, min(2, len(actual[panel[i]]))) for i in range(lo, hi)
                          if actual[panel[i]]]
                reference = [(i, min(2, len(truth[panel[i]]))) for i in range(lo, hi)
                             if truth[panel[i]]]
                assert ranked == reference
                stats["intervals"] += 1
                stats["empty"] += not ranked
                stats["multiple"] += any(count == 2 for _, count in ranked)
    for label in labels:
        arc = [z for z in chart_indices(size, 0) if 4*(18*z-2) >= size]
        for i, start in enumerate(arc):
            for end in arc[i+1:]:
                h = end-start
                s0 = isqrt(radicand(label, 0, start))
                s1 = isqrt(radicand(label, 0, end))
                assert s0-s1-1 >= 6*h
                stats["spacings"] += 1


def interpolate(nodes, values, x):
    return sum(value*prod((x-v)/(u-v) for v in nodes if u != v)
               for u, value in zip(nodes, values))


def check_interpolation(stats):
    for degree in range(1, 6):
        for conic in (False, True):
            order = 2*degree+1+int(conic)
            for base in (2, 3, 4, 5):
                positions = list(range(order+1))
                if base == 5:
                    positions = [j*(j+1)//2 for j in positions]
                nodes = [Fraction(base+i, 2*positions[-1]+10) for i in positions]
                def polynomial(t):
                    if conic:
                        free = 2*t/(1+t*t)
                        root = (1-t*t)/(1+t*t)
                        factor = (1+t*t)**(degree+1)
                    else:
                        free, root, factor = t*t, t, 1
                    a = 3 + free**degree
                    b = 1 + 2*free**degree
                    return (a-root*b)*factor

                values = [polynomial(t) for t in nodes]
                images = [1/t if conic else -t for t in nodes]
                gap = min(b-a for a, b in zip(nodes, nodes[1:]))
                for j, t in enumerate(nodes):
                    denominator = prod(abs(t-u) for u in nodes if u != t)
                    assert denominator >= gap**order*factorial(j)*factorial(order-j)
                for target in images:
                    true = polynomial(target)
                    assert interpolate(nodes, values, target) == true
                    stats["lost node"] += interpolate(nodes[:-1], values[:-1], target) != true
                    stats["interpolations"] += 1
                    stats["scattered"] += base == 5
                if conic:
                    for t in nodes:
                        free = 2*t/(1+t*t)
                        other = 1/t
                        assert free == 2*other/(1+other*other)
                        assert (1-t*t)/(1+t*t) == -(1-other*other)/(1+other*other)
                        # Reversing t instead changes the free coordinate.
                        assert -2*t/(1+t*t) != free
                        stats["reciprocals"] += 1
                assert sum(Fraction(1, factorial(j)*factorial(order-j))
                           for j in range(order+1)) == Fraction(2**order, factorial(order))


def physical():
    r = 166096404
    assert 110730965+48402918+r+240+6 <= 2*r-6962200
    assert 20*268536 < 2**23 and 268536 < 2**19
    assert 166096644-166096532 == 112
    for bits, order in ((6920700, 48), (3496779, 95), (3533981, 94)):
        assert 6962200 >= bits and bits < r
        assert 8*(36+1+1) < 2**10
        assert order*(bits-10) >= 2*r+10
    assert 2**20+2*18**2*8 < 2**22
    assert 94*(3533981-11) >= 2*r+10
    assert 3496779-1 < 3500000
    assert 48*(6920675+8) < 2*r
    assert 95*(3496758+8) < 2*r
    assert 3496778-3496758 < 32
    assert 96*(3460334+7) < 2*r
    for degree in (47, 2**20, 2200000):
        for order, loss in ((2*degree+1, 8), (2*degree+2, 7)):
            assert order < 2**23
            assert 2*r > order*(67+loss)
    assert 320*10**9*8*31557600 < 2**67
    print("physical exponents", 2*r, "packet bits", 3496779,
          "order-95 slack bits", 95*3496769-2*r)


def main():
    physical()
    stats = Counter()
    for size in (512, 1024, 2048):
        check_charts(size, stats)
    check_interpolation(stats)
    for key in ("negative roots", "multiple", "empty", "tie", "floor misses",
                "bad residue", "order one errors", "lost node", "reciprocals",
                "lost mixed term"):
        assert stats[key] > 0, key
    print(dict(stats))


if __name__ == "__main__":
    main()
