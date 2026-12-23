"""Matched displacements on guarded norm windows, using small exact controls."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt


def energy(x, v):
    return 2*x*x+x+9*v*v-2*v


def sites_below(clip):
    points = defaultdict(set)
    limit = isqrt(clip)+1
    for x, v in product(range(-limit, limit+1), repeat=2):
        level = energy(x, v)
        if level < clip:
            points[level].add((x, v))
    return points


def gradient(x, v, a, b):
    return a*(4*x+1)+b*(18*v-2)


def fixed_sites(level, a, b):
    norm = 2*a*a+9*b*b
    square, rem = divmod(72*level+17, norm)
    if rem or isqrt(square)**2 != square:
        return set()
    fixed = set()
    for s in (isqrt(square), -isqrt(square)):
        x, rx = divmod(b*s-1, 4)
        v, rv = divmod(2-a*s, 18)
        if rx == rv == 0:
            fixed.add((x, v))
    return fixed


def reflected_classes():
    stats = Counter()
    table = sites_below(3072)
    for a, b in product(range(-5, 6), repeat=2):
        if gcd(a, b) != 1:
            continue
        norm = 2*a*a+9*b*b
        actual = Counter()
        for level, points in table.items():
            label = 72*level+17
            for x, v in points:
                step, rem = divmod(gradient(x, v, a, b), norm)
                if rem:
                    stats["divisibility only"] += label % norm == 0
                    continue
                assert b % 2 and a % 3 and label % norm == 0
                z, rem = divmod(3*b*(12*x+3)-2*a*(18*v-2), norm)
                assert rem == 0 and label == norm*(18*step**2+z*z)
                partner = x-step*a, v-step*b
                assert partner in points
                assert gradient(*partner, a, b) == -step*norm
                actual[level] += 1
                stats["reflected points"] += 1
                stats["long partners"] += abs(step) > 1
                stats["fixed points"] += step == 0
            stats["levels"] += 1
        fixed = {}
        for level in range(3072):
            if (72*level+17) % norm:
                continue
            predicted = fixed_sites(level, a, b)
            assert predicted == {p for p in table.get(level, ()) if not gradient(*p, a, b)}
            assert len(predicted) <= 1 and len(predicted) == actual[level] % 2
            fixed[level] = len(predicted)
        for mask in (1, 3, 5, 15):
            expected = sum(c for t, c in actual.items() if mask >> (t % 4) & 1) % 2
            found = sum(c for t, c in fixed.items() if mask >> (t % 4) & 1) % 2
            assert expected == found
            stats["masks"] += 1
            stats["lost without fixed line"] += found
    assert all(stats[name] for name in ("divisibility only", "long partners", "lost without fixed line"))
    print("reflect", dict(stats))


def line_origin(a, b, rhs):
    """Solve 4a x+18b v=rhs with a primitive parameter direction."""
    first, second = 4*a, 18*b
    divisor = gcd(first, second)
    if rhs % divisor:
        return None
    first, second, rhs = first//divisor, second//divisor, rhs//divisor
    if second:
        x = rhs*pow(first, -1, abs(second)) % abs(second)
        v = (rhs-first*x)//second
    else:
        x, v = rhs//first, 0
    return x, v, second, -first


def line_matches(level, gap, k, a, b, modulus, stats):
    norm = 2*a*a+9*b*b
    assert not gap % k
    rhs = gap//k - k*norm - a + 2*b
    x, v, p, q = line_origin(a, b, rhs)
    assert gcd(p, q) == 1
    roots = [j for j in range(modulus) if (energy(x+p*j, v+q*j)-level) % modulus == 0]
    if k % modulus:
        assert b % 2 and p % 2
    if p % 2:
        assert len(roots) <= 2
    else:
        assert len(roots)**2 <= 16*modulus
        stats["singular over two"] += len(roots) > 2
    quadratic = 2*p*p+9*q*q
    linear = gradient(x, v, p, q)
    constant = energy(x, v)-level
    disc = linear*linear-4*quadratic*constant
    if disc < 0 or isqrt(disc)**2 != disc:
        return set()
    result = set()
    for signed in {isqrt(disc), -isqrt(disc)}:
        j, rem = divmod(signed-linear, 2*quadratic)
        if rem:
            continue
        assert j % modulus in roots
        source = x+p*j, v+q*j
        target = source[0]+k*a, source[1]+k*b
        assert energy(*source) == level and energy(*target) == level+gap
        result.add((source, target))
    return result


def paired_lines():
    stats = Counter()
    table = sites_below(450)
    for modulus in (4, 8, 16, 32):
        residue = ((modulus//2-2)*pow(9, -1, modulus)) % modulus
        points = [p for t, group in table.items() if t % modulus == residue for p in group]
        matches = defaultdict(set)
        for source, target in product(points, repeat=2):
            if source == target:
                continue
            x, v = source
            dx, dv = target[0]-x, target[1]-v
            k = gcd(dx, dv)
            a, b = dx//k, dv//k
            level = energy(x, v)
            gap = energy(*target)-level
            matches[level, gap, k, a, b].add((source, target))
            stats["pairs"] += 1
            stats["axis"] += a*b == 0
            stats["same level"] += gap == 0
            stats["missed without quadratic"] += k*gradient(x, v, a, b) != gap
            stats["missed without multiples"] += k % modulus == 0
        for key in list(matches):
            level, gap, k, a, b = key
            other = level+modulus
            if other < 450 and 0 <= other+gap < 450:
                matches[other, gap, k, a, b]
        for key, expected in matches.items():
            assert line_matches(*key, modulus, stats) == expected
            stats["lines"] += 1
            stats["empty"] += not expected
    assert all(stats[name] for name in ("same level", "axis", "empty", "singular over two",
                                         "missed without multiples", "missed without quadratic"))
    print("paired lines", dict(stats))


def grid():
    stats = Counter()
    sites = sites_below(512)
    for groups, width in product((2, 3, 4), (3, 5, 7)):
        canonical = {z for z in product(range(width), repeat=groups) if min(z) == 0}
        assert len(canonical) == width**groups-(width-1)**groups
        assert len(canonical) <= groups*width**(groups-1)
        seen = set()
        for base in canonical:
            # The shift library only sees relative differences of the starts.
            shifts = [(j, j+1, 2+base[j] % 3) for j in range(groups-1)]
            for first, second, radius in shifts:
                gap = 8*(base[second]-base[first])+64
                points = {}
                for common in range(width-max(base)):
                    start = tuple(i+common for i in base)
                    seen.add(start)
                    t = 34+8*start[first]
                    for x, v in sites[t]:
                        for u, w in sites[t+gap]:
                            if max(abs(u-x), abs(w-v)) <= radius:
                                stats["repeated partners"] += (x, v) in points
                                assert points.setdefault((x, v), common) == common
                stats["occupied lines"] += bool(points)
                stats["incidences"] += len(points)
            stats["translation classes"] += 1
        assert len(seen) == width**groups
        stats["draws"] += len(seen)
    assert stats["incidences"] and stats["repeated partners"]
    print("high word", dict(stats))


def physical():
    r, k = 166096404, 110730963
    log_y = 221229713 - (49116055-2*116054)
    radius, size = 86000000, 151000000
    # Round all costs up to powers of two. The union includes 56 quartets.
    union = 6+2*31
    assert radius < k and r-k+28 < radius
    near = 5+2*radius+union
    multiples = 5+27+(4*r-3*k+1)//2+union
    divisor = 4*65536+(2*r+15)//16
    assert (size+1)//2+4+r-k < size
    other = 2+divisor+size+union
    debits = [log_y-cost for cost in (near, multiples, other)]
    assert min(debits) > 300002
    print("log2 Y lower, divisor exponent, debit bits", log_y, divisor, debits)


if __name__ == "__main__":
    physical()
    reflected_classes()
    paired_lines()
    grid()
