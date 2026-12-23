"""Physical height joins with disjoint projections of a uniform binary lift."""

from collections import Counter, defaultdict
from itertools import permutations
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeistwist import inverse, square
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import up


def circle_checks():
    circles = defaultdict(list)
    for a in range(-63, 65, 4):
        for b in range(-64, 65, 2):
            radius, w = square(a, b)
            if radius <= 4096:
                circles[radius].append((a, b, (w+1)//8))
    stats = Counter()
    for points in circles.values():
        for (a, b, e), (c, d, f) in permutations(points, 2):
            scale = gcd(c-a, d-b)
            i, j = (c-a)//scale, (d-b)//scale
            length = ((a+c)*(-j)+(b+d)*i)//(2*(i*i+j*j))
            assert scale % 4 == 0 and gcd(i, j) == 1
            assert (a+c, b+d) == (-2*length*j, 2*length*i)
            norm = (i+j)**2-2*j*j
            assert 2*(f-e) == scale//2*length*norm
            assert (f-e) % 64 and f != e
            stats["ordered differences"] += 1
            stats["reversed sign"] += 2*(f-e) != -scale//2*length*norm
            stats["missing two"] += f-e != scale//2*length*norm
    for bound in (64, 128, 256, 512):
        histogram = Counter()
        gaps = Counter()
        same = 0
        disks = [row for radius, row in circles.items() if radius <= bound]
        for points in disks:
            histogram.update(f-e for (_, _, e), (_, _, f) in permutations(points, 2))
            for partners in disks:
                addresses = [e-3*f for _, _, e in points for _, _, f in partners]
                same += len(addresses)
                gaps.update(v-u for u, v in permutations(addresses, 2))
        predicted = Counter()
        for a, count in histogram.items():
            for c, amount in histogram.items():
                predicted[a-3*c] += count*amount
        # Include pairs sharing one endpoint when the gap is unrestricted.
        shared = sum(map(len, disks))
        for a, count in histogram.items():
            predicted[a] += shared*count
            predicted[-3*a] += shared*count
        assert predicted == gaps
        assert not any(a % 64 == 0 for a in histogram)
        stats["gap bins"] += len(gaps)
        stats["zero gaps"] += gaps[0]
        stats["diagonal excluded"] += same
    print("Circle and gap checks", dict(stats))


def actual_terms(series, y, common, stride):
    groups = defaultdict(list)
    degree = y//2-1
    for right in range(degree//3+1):
        left = degree-3*right
        for e, _ in series.get(left, ()):
            for f, _ in series.get(right, ()):
                x = 1+4*(e-3*f)
                groups[x % common].append((left, x % stride//common, x//stride))
    return groups


def reconstruct(series, y, base, common, stride, m, first, stats):
    """A left or right term alone determines a candidate partner in the centered box."""
    height = y//2-1
    address = (base-1)//4
    inv = pow(3, -1, m//4)
    terms = []
    for degree, row in series.items():
        if first:
            missing, rem = divmod(height-degree, 3)
            if rem:
                continue
        else:
            missing = height-3*degree
        if missing < 0:
            continue
        for value, _ in row:
            target = (value-address)*inv if first else address+3*value
            point = inverse((missing % (m//2), target % (m//4)), m)
            stats["centered inversions"] += 1
            radius, w = square(*point)
            if radius != 4*missing+1:
                continue
            opposite = (w+1)//8
            left, e, f = (degree, value, opposite) if first else (missing, opposite, value)
            x = 1+4*(e-3*f)
            if x % common == base:
                terms.append((left, x % stride//common, x//stride))
                stats["wrong address sign"] += (1+4*(e+3*f)) % stride != x % stride
    return terms


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            bit = row.bit_length()-1
            if bit not in basis:
                basis[bit] = row
                break
            row ^= basis[bit]
    return len(basis)


def profile(edges, lifts, stats):
    columns = defaultdict(list)
    rows = [0]*lifts
    for degree, value, _ in edges:
        columns[degree].append(value)
        rows[value] ^= 1 << degree
    private = {values[0] for values in columns.values() if len(values) == 1}
    dimension = rank(rows)
    assert len(private) <= dimension <= sum(bool(row) for row in rows)
    stats["private pivots"] += len(private)
    stats["rank"] += dimension
    stats["scalar rank"] += int(any(row.bit_count() % 2 for row in rows))
    stats["groups"] += 1


def check_products(left, right, lifts, width, mask, stats):
    complement = (lifts-1)^mask
    target = Counter((lift, slot % width) for _, lift, slot in left)
    first = Counter((lift & mask, r, slot % width) for r, lift, slot in left)
    second = Counter((lift & complement, r) for r, lift, _ in right)
    total_a = sum(sum(n for (a, _, _), n in first.items() if a == lift & mask)
                  for lift in range(lifts))
    total_b = sum(sum(n for (b, _), n in second.items() if b == lift & complement)
                  for lift in range(lifts))
    assert total_a == len(left)*2**complement.bit_count()
    assert total_b == len(left)*2**mask.bit_count()
    joined = Counter()
    for (low, r, slot), count in first.items():
        for (high, other), multiplicity in second.items():
            if r == other:
                joined[low | high, slot] += count*multiplicity
    crosses = Counter()
    for j, (r, a, slot) in enumerate(left):
        for k, (other, b, _) in enumerate(left):
            if j != k and r == other:
                crosses[(a & mask) | (b & complement), slot % width] += 1
    assert joined == target+crosses
    stats["crosses"] += sum(crosses.values())
    stats["negative"] += sum(slot < 0 for _, _, slot in left)
    stats["physical terms"] += len(left)
    while width:
        stats["nodes"] += width*lifts
        stats["changed counts"] += len(crosses)
        stats["changed parities"] += sum(count % 2 for count in crosses.values())
        stats["negated slot errors"] += sum(
            target[lift, slot] != target[lift, -slot % width]
            for lift in range(lifts) for slot in range(width))
        for counts in (target, joined, crosses):
            folded = Counter()
            for (lift, slot), count in counts.items():
                folded[lift, slot % max(1, width//2)] += count
            counts.clear()
            counts.update(folded)
        assert joined == target+crosses
        width //= 2
    if complement:
        missing = complement & -complement
        stats["missing bit errors"] += sum(
            joined[lift ^ missing, 0] > 0 for lift in range(lifts))


def run(wheel, k, d, s, large=False):
    size, q, common = wheel << k, 1 << s, wheel << d
    stride = size//q
    lifts = stride//common
    assert lifts == 1 << (k-d-s)
    bits = k-d-s
    masks = {(1 << (bits//2))-1, sum(1 << j for j in range(0, bits, 2))}
    if large:
        m = 4*isqrt(1 << (size-1).bit_length())
        assert (size-1).bit_length() % 2 == 0 and common % m == 0
        fraction = 3 if k == 11 else 4
        begin = fraction*size//16+2
    else:
        begin = 2*up(175*size, 2048)
    stats = Counter()
    series = factor((begin+12 if large else size)//2)
    for y in range(begin, size, 2):
        if y % 3 == 0:
            continue
        groups = actual_terms(series, y, common, stride)
        line = coefficients(series, y)[0]
        valid = [b for b in range(1, common, 4)
                 if (2*y*y-b*b+1) % (2 << d) == 1 << d and gcd(2*y*y-b*b, wheel) == 1]
        if not valid:
            continue
        stats["heights"] += 1
        for base in valid:
            edges = groups[base]
            expected = Counter((lift, slot) for _, lift, slot in edges)
            for lift in range(lifts):
                x0 = base+common*lift
                for slot in range(-2*q, 2*q):
                    assert expected[lift, slot] == line[(x0+slot*stride-1)//4]
            profile(edges, lifts, stats)
            stats["starts"] += lifts
            stats["contributions"] += len(edges)
            if large:
                left = reconstruct(series, y, base, common, stride, m, True, stats)
                right = reconstruct(series, y, base, common, stride, m, False, stats)
                assert sorted(edges) == sorted(left) == sorted(right)
            else:
                left = right = edges
            for mask in sorted(masks):
                check_products(left, right, lifts, 4*q, mask, stats)
        if large and stats["heights"] == 2:
            break
    print("Shape", (wheel, k, d, s), dict(stats))
    return stats


if __name__ == "__main__":
    circle_checks()
    tiny = Counter()
    for shape in ((1, 7, 3, 2), (5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        tiny.update(run(*shape))
    print("Small totals", dict(tiny))
    for shape in ((5, 11, 9, 0), (5, 13, 10, 0)):
        run(*shape, large=True)
