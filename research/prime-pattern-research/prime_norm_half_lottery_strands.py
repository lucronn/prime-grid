"""Exact clipped line sums, moving masks, binary profiles and paired selection."""

from collections import Counter, defaultdict
from fractions import Fraction as Fr
from itertools import product
from math import comb, gcd, isqrt

from flint import fmpz

from prime_norm_half_lottery_carries import centered, two_part
from prime_norm_half_lottery_euler import HIGH, LOW, log_bounds
from prime_norm_half_lottery_lifts import progressions
from prime_norm_half_lottery_lines import (
    arcs, combine, det, evaluate, intersect, metric, projected, restriction,
)
from prime_norm_half_lottery_orbits import cells, first, geometry, high_root, inverse, second, sites
from prime_norm_half_lottery_relabel import binary_rank
from prime_norm_half_lottery_runs import gauss


def reduced_chart(target, m, s, e):
    """One affine chart modulo 2m². The repeated coordinates give norm 3:4."""
    v = inverse(s, target, e, 2*m*m)
    deriv = 12*v+6*e-1
    slope = -(16*s+3)*pow(deriv, -1, 2*m) % (2*m)
    vectors = gauss((slope, slope, slope, 2), (2*m, 2*m, 2*m, 0))
    u, w = [(row[0], row[3]//2) for row in vectors]
    assert abs(det(u, w)) == 2*m and 2*metric(u, u) <= 25*m
    assert two_part(u[0]) == two_part(u[1]) != 0

    def linear(direction):
        value = deriv*direction[0]+(16*s+3)*direction[1]
        assert value % (2*m) == 0
        return value//(2*m)

    constant = (first(v, e)+second(s)-target)//(2*m*m)
    coeff = metric(u, u), linear(u), 2*metric(u, w), metric(w, w), linear(w), constant
    return v, u, w, coeff


def signs_on_run(run, length, poly, modulus, turns):
    signs = []
    for i in range(min(4, length)):
        turn, rem = divmod(evaluate(*poly, run.start+i*run.step), modulus)
        assert not rem and 0 <= turn < turns
        signs.append(1-2*(turn % 2))
    cycles, tail = divmod(length, 4)
    return cycles*sum(signs)+sum(signs[:tail]), signs


def line_sum(poly, modulus, turns, stats):
    """Count and alternate the turns without expanding a clipped progression."""
    pieces = arcs(*poly, modulus, turns)
    roots = progressions(*poly, modulus.bit_length()-1)
    stats["lines"] += 1
    stats["empty real clips"] += not pieces
    stats["two intervals"] += len(pieces) == 2
    stats["unclipped false positives"] += bool(roots) and not pieces
    total = alternating = 0
    for piece, (r, period) in product(pieces, roots):
        run = intersect(piece, r, period)
        length = max(0, (run.stop-run.start+period-1)//period)
        if not length:
            continue
        contribution, signs = signs_on_run(run, length, poly, modulus, turns)
        total += length
        alternating += contribution
        stats["runs"] += 1
        stats["first sign fails"] += length*signs[0] != contribution
        stats["saved reads"] += max(0, length-4)
        stats["nonconstant signs"] += len(set(signs)) > 1
    return total, alternating, pieces, roots


def shell(target, size, m, e, turns, stats):
    """Check the scalar reader against explicit points, retaining their addresses."""
    step = 2*size**2
    modulus = (size//m)**2
    points = set()
    for s in range(m):
        v, u, w, coeff = reduced_chart(target, m, s, e)
        stats["charts"] += 1
        stats["even directions"] += gcd(*u) % 2 == 0
        expected_step = size//m//gcd(size//m, u[0])
        occupancy = 0
        for j in projected(coeff, modulus, turns):
            poly = restriction(coeff, j)
            count, signed, pieces, roots = line_sum(poly, modulus, turns, stats)
            found = set()
            for piece, (r, period) in product(pieces, roots):
                for z in intersect(piece, r, period):
                    assert z not in found
                    found.add(z)
                    x, y = combine(z, u, j, w)
                    point = v+m*x, s+m*y, e
                    index, rem = divmod(first(point[0], e)+second(point[1])-target, step)
                    assert not rem and 0 <= index < turns
                    assert (*point, index) not in points
                    points.add((*point, index))
            assert count == len(found)
            assert signed == sum(1-2*((evaluate(*poly, z)//modulus) % 2) for z in found)
            classes = Counter(z % expected_step for z in found)
            assert len(classes) <= 2
            if found:
                stats["occupied lines"] += 1
                stats["second class needed"] += len(classes) == 2
                stats["lost with best one"] += len(found)-max(classes.values())
                stats["canceled pairs"] += (count-abs(signed))//2
            if roots and pieces and not found:
                stats["unclipped false positives"] += 1
            occupancy += count
        # A' is an integer upper bound for the outer radius divided by two.
        extent = step*(turns-1)
        radius = isqrt((96*(target+extent)+31)//384)+1
        bound = (4+8*radius//isqrt(m**3)+extent//m**3
                 +8*(isqrt(extent)+1)//size)
        assert occupancy <= bound
        stats["occupied classes"] += occupancy > 0
    return points


def inside(point, size, mask):
    v, t, e = point
    return (e, (v+size//2)//size, (t+size//2)//size) in mask


def inward(point, target, size, margin):
    v, t, e = point
    height = first(v, e)+second(t)
    if height <= target:
        return False
    if any(abs(centered(z, size)) >= size//2-margin for z in (v, t)):
        return False
    if 4*abs(v) >= isqrt(target//3):
        moved = v-margin if v > 0 else v+margin
        return v*moved >= 0 and first(moved, e)+second(t) <= target
    moved = t-margin if t > 0 else t+margin
    return (t*moved >= 0 and second(t) <= target-e and
            first(v, e)+second(moved) <= target)


def shell_checks():
    stats = Counter()
    for h, radius, offset in product(range(3, 7), (8, 16, 32), (0, 13, 47)):
        size = 2**h
        target = 49*(radius*size)**2//16+offset
        turns = 2*radius+1
        true = {(*pt, j) for j in range(turns) for pt in sites(target+2*size**2*j)}
        stats["direct sites"] += len(true)
        for smaller in (size, size//2):
            mask = set(cells(geometry(target, smaller)))
            for v, t, e, j in true:
                hit = inside((v, t, e), smaller, mask)
                assert j or hit
                stats["accepted neighbors"] += bool(j) and hit
                stats["outside neighbors"] += not hit
                if inward((v, t, e), target, smaller, max(1, smaller//8)):
                    assert hit
                    stats["inward certified"] += 1
        for d in range(h-1):
            m = size >> d
            result = set()
            for e in (0, 1):
                result |= shell(target, size, m, e, turns, stats)
            assert result == true
            stats["panels"] += 1
            stats["projected sites"] += len(result)
    print("shell", dict(stats))


def long_runs():
    stats = Counter()
    for poly, bits in product(((1, -1, 0), (1, 0, -1), (4, 4, -3), (6, 5, 1)), (1, 4, 8)):
        modulus = 2**bits
        turns = 4096
        count, signed, pieces, roots = line_sum(poly, modulus, turns, stats)
        direct = [evaluate(*poly, z)//modulus for part in pieces for z in part
                  if evaluate(*poly, z) % modulus == 0]
        assert count == len(direct) and signed == sum(1-2*(x % 2) for x in direct)
        stats["two root lines"] += len(roots) == 2
    for start, length in product((-25, 0, 17), range(1, 81)):
        run = range(start, start+length)
        value, signs = signs_on_run(run, length, (1, -1, 0), 2, 8192)
        assert value == sum((-1)**(j*(j-1)//2) for j in run)
        stats["two sign misses"] += sum(signs[j % 2] for j in range(length)) != value
        stats["merged runs"] += 1
    print("long", dict(stats))


def transform(table, upward):
    """Subset or superset XOR. Both transforms are involutions."""
    values = table.copy()
    half = 1
    while half < len(values):
        for start in range(0, len(values), 2*half):
            for i in range(start, start+half):
                if upward:
                    values[i+half] ^= values[i]
                else:
                    values[i] ^= values[i+half]
        half *= 2
    return values


def rank_degree(table, stats):
    length = len(table)
    coeff = transform(table, True)
    assert transform(coeff, True) == table
    degree = max((i.bit_count() for i, x in enumerate(coeff) if x), default=-1)
    taylor = transform(table, False)
    rank = length-next((i for i, x in enumerate(taylor) if x), length)
    if length <= 1024:
        word = sum(val << i for i, val in enumerate(table))
        mask = (1 << length)-1
        rotations = [((word << i) | (word >> (length-i))) & mask for i in range(length)]
        assert rank == binary_rank(rotations)
        stats["direct ranks"] += 1
    stats["terms"] += sum(coeff)
    return rank, degree


def profile_checks():
    stats = Counter()
    panels = [(t, step, bits, isqrt(step//2))
              for t, step, bits in product((13, 31), (8, 32), (8, 10, 12))]
    panels.extend((49*256**2//16+offset, 8, 8, 64) for offset in (0, 13, 47))
    for target, step, bits, size in panels:
        length = 2**bits
        frozen = set(cells(geometry(target, size)))
        raw, fixed, screened = [], [], []
        last = target+step*(length-1)
        # Independent norm count from a divisor-character sieve on these labels.
        labels = [96*(target+i*step)+31 for i in range(length)]
        counts = [0]*length
        for divisor in range(1, isqrt(96*last+31)+1, 2):
            if divisor % 3 == 0:
                continue
            start = -labels[0]*pow(96*step, -1, divisor) % divisor
            for j in range(start, length, divisor):
                if divisor**2 <= labels[j]:
                    counts[j] += 1 if divisor % 3 == 1 else -1
        for i, label in enumerate(labels):
            locations = list(sites(target+i*step))
            assert len(locations) == counts[i]
            current = set(cells(geometry(target+i*step, size)))
            assert all(inside(point, size, current) for point in locations)
            raw.append(len(locations) % 2)
            fixed.append(sum(inside(point, size, frozen) for point in locations) % 2)
            screened.append(raw[-1] if label % 5 else 0)
            if label % 5 == 0 and label % 25:
                assert not locations
                stats["forced zeros"] += 1
            if label % 25 == 0:
                stats["odd at multiples of 25"] += raw[-1]
            stats["changed mask"] += current != frozen
            stats["entries"] += 1
        for kind, table, modes in (("true", raw, 10), ("fixed", fixed, 10),
                                   ("screened", screened, 5)):
            rank, degree = rank_degree(table, stats)
            stats[kind+" ones"] += sum(table)
            stats[kind+" empty"] += not any(table)
            if any(table):
                stats[kind+" maximum rank deficit"] = max(stats[kind+" maximum rank deficit"],
                                                           length-rank)
                assert degree >= bits//modes and rank > length//16
                width = length//16
                error = 0
                for j in range(width):
                    weight = sum(table[j::width])
                    assert weight < 16
                    error += min(weight, 16-weight)
                assert 15*error >= sum(table)
                stats[kind+" periodic errors"] += error
                stats[kind+" minimum degree gap"] = min(stats.get(kind+" minimum degree gap", bits),
                                                          degree-bits)
    print("profiles", dict(stats))


def extrema(a, b, c, index, size):
    left = size*index-size//2
    right = left+size-1
    middle = max(left, min(0, right))
    return (evaluate(a, b, c, middle),
            max(evaluate(a, b, c, left), evaluate(a, b, c, right)))


def cell_mask(target, size):
    """Comparison test on large bins where a clipped height has inner endpoints zero."""
    boxes = range(-isqrt(target)//size-2, isqrt(target)//size+3)
    halves = {y: extrema(8, 3, 0, y, size) for y in boxes}
    result = set()
    for e, x in product((0, 1), boxes):
        low, _ = extrema(6, 6*e-1, e, x, size)
        # The rounded inner endpoint leaves the bin when the next integer fits.
        left = x*size-size//2
        upper = max(first(left-1, e), first(left+size, e))
        for y, (bottom, top) in halves.items():
            if low+bottom <= target < upper+top:
                result.add((e, x, y))
    return result


def outward(x):
    return x+1 if x > 0 else x-1


def diagonal_checks():
    stats = Counter()
    for size, radius, offset in product((4, 8, 16, 32, 64), (2, 4, 8, 16), (0, 13, 47, 516)):
        target = 49*(size*radius)**2//16+offset
        labels = range(-isqrt(target)//size-2, isqrt(target)//size+3)
        current = set(cells(geometry(target, size)))
        rectangular = cell_mask(target, size)
        assert current <= rectangular
        stats["clipping extras"] += len(rectangular-current)
        for e in (0, 1):
            vertical = {y: extrema(8, 3, 0, y, size)[0] for y in labels}
            horizontal = {x: extrema(6, 6*e-1, e, x, size)[0] for x in labels}
            disk = {(x, y) for x in labels for y in labels
                    if horizontal[x]+vertical[y] <= target}
            boundary = {(x, y) for x, y in disk if (outward(x), outward(y)) not in disk}
            ordinary = {(x, y) for branch, x, y in current if branch == e}
            assert ordinary <= boundary
            axis = {(x, y) for x, y in disk if x in (0, 1) or y in (0, 1)}
            assert len(axis) == len(boundary)
            stats["branches"] += 1
            stats["ordinary cells"] += len(ordinary)
            stats["padded cells"] += len(boundary)
            stats["disk cells"] += len(disk)
            stats["changed branches"] += ordinary != boundary
            aggregate = Counter()
            for s in range(size):
                intercept = high_root(s, target, e, size, 2*size)
                r = inverse(s, target, e, size)
                slope = -(16*s+3)*pow(12*r+6*e-1, -1, 2*size) % (2*size)
                assert slope % 4 == (1 if e else 3)
                active = {(x, y) for x, y in disk if (x-intercept-slope*y) % (2*size) == 0}
                translated = {(outward(x), outward(y)) for x, y in active
                              if (outward(x), outward(y)) in disk}
                assert len(active)-len(translated) == len(active & boundary)
                stats["weighted checks"] += 1
                stats["active boundary"] += len(active & boundary)
                stats["active ordinary"] += len(active & ordinary)
                stats["nonzero differences"] += len(active ^ translated)
                stats["canceled at slope"] += len(active & translated)
                stats["axis control misses"] += len(active & boundary) != len(active & axis)
                aggregate.update(active)
                aggregate.subtract(translated)
            stats["nonzero after pooling"] += sum(x != 0 for x in aggregate.values())
            stats["odd after pooling"] += sum(x % 2 for x in aggregate.values())
    print("diagonal", dict(stats))


def selection_panel(wheel, width, length, stats, base=10013):
    spacing = wheel*width//2
    worlds = defaultdict(list)
    twins = good = unstable = partial = possible = 0
    positions = 4
    for a in range(length):
        block, index = divmod(a, 2*spacing)
        degrees = [base+4*a+i*32768 for i in range(positions)]
        masks = tuple(geometry(t, 128) for t in degrees)
        assert all(set(cells(mask)) == cell_mask(t, 128) for mask, t in zip(masks, degrees))
        labels = [96*t+31 for t in degrees]
        screen = tuple(gcd(value, wheel) == 1 for value in labels)
        primes = tuple(int(fmpz(value).is_prime()) for value in labels)
        assert all(p <= keep for p, keep in zip(primes, screen))
        stats["mask comparisons"] += positions
        if (block+1)*2*spacing > length:
            partial += 1
            key = ("tail", a)
        else:
            key = (block, index % spacing)
        worlds[key].append((masks, screen, primes))
    values = Counter()
    for group in worlds.values():
        if len(group) == 1:
            values[max(group[0][2])] += 1
            continue
        (mask1, screen1, a), (mask2, screen2, b) = group
        assert screen1 == screen2
        possible += 2*(any(a) or any(b))
        twins += 2*any(x and y for x, y in zip(a, b))
        if mask1 != mask2:
            unstable += 2
            values[max(a)] += 1
            values[max(b)] += 1
        else:
            good += 2
            optimum = max(Fr(x+y, 2) for x, y in zip(a, b))
            values[optimum] += 2
    assert good+partial+unstable == length == sum(values.values())
    optimum = sum(max(p, q)*n*m for p, n in values.items() for q, m in values.items())/Fr(length**2)
    bound = (1-(1-Fr(possible, length))**2)/2+Fr(twins+2*(partial+unstable), length)
    assert optimum <= bound
    stats["pairs"] += (length-partial)//2
    stats["unstable"] += unstable//2
    stats["twins"] += twins//2
    stats["partial starts"] += partial
    stats["panels"] += 1
    stats["nonvacuous bounds"] += bound < 1


def pairing_checks():
    stats = Counter()
    for wheel, width, extra in product((5, 35), (8, 32), (0, 1)):
        length = 3*wheel*width+extra*(wheel*width//9)
        selection_panel(wheel, width, length, stats)
    print("selection", dict(stats))
    edges = Counter()
    assert (1, 0, 0) in cell_mask(56834, 128)
    upper = first(-65, 0)+second(-64)
    assert (0, 0, 0) in cell_mask(upper-1, 128)
    assert (0, 0, 0) not in cell_mask(upper, 128)
    for wheel, width, boundary in product((5, 35), (8, 32), (24512, 57217, upper)):
        length = 3*wheel*width
        selection_panel(wheel, width, length, edges, boundary-wheel*width)
    assert edges["unstable"] > 0
    print("selection edges", dict(edges))


def carry_checks():
    stats = Counter()
    for bits in range(3, 9):
        size = 2**bits
        for precision in range(1, bits+1):
            limit = 2**(bits-precision)
            for degree in range(limit+1):
                values = [comb(n, degree) % 2**precision for n in range(size)]
                assert all(comb(size+n, degree) % 2**precision == value
                           for n, value in enumerate(values))
                diffs = [a != b for a, b in zip(values, values[size//2:])]
                assert diffs == [degree == limit]*(size//2)
                if degree == limit:
                    assert all((a-b) % 2**precision == 2**(precision-1)
                               for a, b in zip(values, values[size//2:]))
                    stats["sharp thresholds"] += 1
                stats["periods"] += 1
    print("carry", dict(stats))


def block_schedule(length, b):
    r = length-b
    end = length-(b+1)//2
    while r <= end:
        delta = min(r-350, (length-r-30_000_000-1000)//5, end-r)
        assert delta >= 0
        n = r-delta-102
        assert n >= 248
        low = length-r-delta-10_000_000
        assert 2*(length-r)+2+n == 2*length-r-delta-100
        assert 2*(length-r)+2 >= b+10
        twice_capacity = 4+max(4, 6+2*length-3*low, 2*(2*(length-r)+2+n-3*low), 7+n)
        yield n, n-33-(twice_capacity+1)//2
        r += delta+1


def physical_checks():
    length = 166_096_399
    high_mask = 110_730_990
    start_column = 1024*32767
    wheel_bits = 8_388_631
    log2, _ = log_bounds(Fr(2))
    assert 2*Fr(9, 4)*(Fr(9, 4)+9) < 64
    assert 2*100 < 384 and 2*high_mask-4 > length+5
    assert 1024*LOW/32 > Fr(1, 2**22)
    assert 81+2*length-3*((2*length+2)//3+90) <= -189
    assert 320*10**9*8*365*86400 < 2**67
    for b in (110_730_997, 166_096_015):
        blocks = list(block_schedule(length, b))
        assert min(exponent for _, exponent in blocks) >= 85
        bits = 2*length-21-b
        level = bits//2-110
        within = 18*Fr("1.12")*(1+Fr(1, 2**190))/(level*log2)**2
        reciprocal = Fr(1, 2**248)
        across = HIGH**2*(1+Fr("106.325")*reciprocal)+Fr(1, 2**200)
        excess = (HIGH*reciprocal+within+1023*across)/(1024*LOW**2)-1
        fail = excess/(excess+Fr(15, 16)**2)+32*(Fr(1, 2**46)+Fr(1, 2**188))/LOW
        joint = 1-len(blocks)*fail**2
        assert joint > Fr(".96")
        print("schedule", b, len(blocks), "min n, classes", min(n for n, _ in blocks),
              min(exponent for _, exponent in blocks), "one fail, joint", float(fail), float(joint))

        # The total movement over all real masks and all positions costs < 2^32 R².
        s = bits-2*(length-high_mask)-wheel_bits-128
        assert s > 46_000_000 and 36*Fr(4, 3)*start_column+1 < 2**32
        assert 2*(length-high_mask)+32+wheel_bits+s-bits <= -96
        assert 1_782*Fr(16, 1000)*(1+Fr(1, 2*15**2)) < 30
        twin = 18*10*(1+Fr(1, 2**190))/(level*log2)**2
        hit = 2*start_column*HIGH
        ceiling = (1-(1-hit)**2)/2+2*start_column*twin+Fr(1, 2**95)
        error = LOW-2*twin-Fr("1.259e-9")-Fr(1, 2**95)
        assert ceiling < Fr(".49212") and error > Fr("1.17696e-8")
        print("selection", b, "s", s, "pair upper", float(twin), "success", float(ceiling),
              "slot error", float(error), "word errors", float(2*start_column*error))
        print("term exponents raw, zero fill", bits//30-27, bits//15-27)


if __name__ == "__main__":
    shell_checks()
    long_runs()
    profile_checks()
    diagonal_checks()
    pairing_checks()
    carry_checks()
    physical_checks()
