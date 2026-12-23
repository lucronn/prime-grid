"""Binary sections, a shortened product and rank of a rectangular Euler table."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb

from flint import fmpz_mat, nmod_mat

from quadratic_line_radius_strip_singular_cancel_cube import class_counts, credit, joint, vertices
from quadratic_line_radius_strip_singular_cancel_projection import Circle, step
from quadratic_line_radius_strip_singular_hecke import divisor_mark
from quadratic_line_radius_strip_singular_homogeneous_iid import price
from quadratic_line_radius_strip_singular_homogeneous_margin import FALSE, HIGH, LOW, START, Y
from theta_decode import powers


T = 23
L = 1 << T


def flat(mask):
    """Number of vertices in a rank-three flat, or zero for a dependent quartet."""
    singles = sum((mask >> i) & 1 for i in (0, 1, 3, 6))
    pairs = mask.bit_count()-singles
    if singles == 4 or (singles and pairs == 3):
        return 4
    if singles+pairs == 5:
        return 5
    if singles+pairs == 4:
        return 6
    if singles+pairs < 3:
        return 0
    if singles == 2:
        singletons = [i for i in (1, 2, 4, 7) if mask & (1 << (i-1))]
        if mask & (1 << ((singletons[0] ^ singletons[1])-1)):
            return 0
    return 8


@cache
def transitions(mask):
    columns = [x for x in range(16) if min(x, 15-x) == 0
               or mask & (1 << (min(x, 15-x)-1))]
    return [Counter(x & tight for x in columns) for tight in range(16)]


def prefix_flats(t, size):
    bits = f"{size-1:0{t}b}"
    counts = []
    for mask in range(128):
        moves = transitions(mask)
        counts_by_tight = [0]*15+[1]
        for bit in bits:
            if bit == "0":
                counts_by_tight = [number*moves[k][0] for k, number in enumerate(counts_by_tight)]
            else:
                next_counts = [0]*16
                for k, number in enumerate(counts_by_tight):
                    if number:
                        for dest, mult in moves[k].items():
                            next_counts[dest] += number*mult
                counts_by_tight = next_counts
        counts.append(sum(counts_by_tight))
    for bit in range(7):
        for mask in range(128):
            if mask & (1 << bit):
                counts[mask] -= counts[mask ^ (1 << bit)]
    assert sum(counts) == size**4 and min(counts) >= 0
    totals = Counter()
    for mask, number in enumerate(counts):
        s = flat(mask)
        if s:
            totals[s] += number
    assert all(number % 24 == 0 for number in totals.values())
    return Counter({s: count//24 for s, count in totals.items()})


def prefix_checks():
    checks = 0
    for t in (3, 4):
        cube = [[1]+v for v in vertices(t)]
        counts = Counter()
        for size in range(1, len(cube)+1):
            for initial in combinations(cube[:size-1], 3):
                rows = [*initial, cube[size-1]]
                if fmpz_mat(rows).rank() == 4:
                    s = sum(fmpz_mat(rows+[v]).rank() == 4 for v in cube)
                    counts[s] += 1
            assert counts == prefix_flats(t, size)
            checks += 1
    assert prefix_flats(T, L) == class_counts(T)
    print("bounded flat counts", checks)


def short_floor(size):
    basic = size*LOW-comb(size, 2)*joint(2)[1]-size*(FALSE+joint(2)[1])
    gain = sum(count*credit(s)*(joint(4)[0]-F(2, s)*(size-4)*joint(5)[1])
               for s, count in prefix_flats(T, size).items())
    return basic+gain


def shortening():
    top = 3*L//4
    assert LOW-top*joint(2)[1]-FALSE-comb(top, 4)*joint(5)[1] > 0
    assert joint(4)[0] > F(top, 2)*joint(5)[1]
    for ratio in (F(11, 16), F(45, 64), F(91, 128), F(23, 32), F(3, 4)):
        count = int(L*ratio)
        print("prefix, vertices, lower", str(ratio), count, float(short_floor(count)))
    lo, hi = 4, top
    while hi-lo > 1:
        mid = (lo+hi)//2
        if short_floor(mid) > F(1, 2):
            hi = mid
        else:
            lo = mid
    assert short_floor(lo) < F(1, 2) < short_floor(hi)
    print("first, binary, reduction, adjacent floors", hi, bin(hi), 1-hi/L,
          float(short_floor(lo)), float(short_floor(hi)))
    print("available seconds at even ceiling", price(2, (hi+1)//2)[:2])
    print("first flat counts", dict(prefix_flats(T, hi)))


def rectangular_rate(k):
    if k == 1:
        return LOW, HIGH
    eps = F(1, 2**240)
    return (1-F(28*k, Y))*LOW**k-eps, (1+F(1, Y))**(28*k)*HIGH**k+eps


def dependent(t):
    size = 2**t
    rectangles = (6**t-2*size**2+size)//8
    return 12*size*rectangles+size*(size-1)*(6**t-size**2)


def rank_projection():
    assert 3*229+5 == 692 and 692//25 < 28
    assert 166_096_800+692+10+390 < START-94
    cells = L**2
    collisions = cells*(L-1)
    low2, high2 = rectangular_rate(2)
    high3 = rectangular_rate(3)[1]
    high4 = rectangular_rate(4)[1]
    emin = cells*LOW
    evar = cells*HIGH+cells*(cells-1)*high2-emin**2
    cmax = collisions*high2
    cvar = (cmax+collisions*(collisions-1)*high4
            +(4*(L-1)*collisions+dependent(T))*high3-(collisions*low2)**2)
    e, c = F(".96")*emin, F("1.2")*cmax
    loss = evar/(emin-e)**2+cvar/(c-cmax)**2+cells*FALSE/1000
    rank = e**3/(e+c)**2-1000
    assert rank > 1_500_000 and loss < F(".05")
    print("prime mean lower, collision mean upper, probability, rank",
          float(emin), float(cmax), float(1-loss), int(rank))
    lo = L//16
    assert F(".07") < lo*LOW and (5*L//4)*LOW < F("1.41")
    assert high2 < F("1.0001")*LOW**2
    assert high3 < F("1.0001")*LOW**3
    assert high4/6 < F(".1667")*LOW**4
    assert 26**4 < lo
    cubic = (F(lo-1, lo)*F(lo-2, lo)*rectangular_rate(3)[0]/2-high3/52)/LOW**3
    assert cubic > F(".480") and 5*L//4*FALSE < F("1e-7")
    def lower(x):
        return x-F("1.0001")*x*x+F(".480")*x**3-F(".1667")*x**4-F("1e-7")
    endpoints = [lower(F(x)) for x in (".07", "1.41")]
    assert min(endpoints) > F(".065")
    print("wrong-scalar endpoint floors", list(map(float, endpoints)))


def rank_check(rows, width):
    pivots = {}
    for row in rows:
        while row:
            k = row.bit_length()
            if k not in pivots:
                pivots[k] = row
                break
            row ^= pivots[k]
    degrees = [row.bit_count() for row in rows]
    edges = sum(degrees)
    degrees += [sum((row >> i) & 1 for row in rows) for i in range(width)]
    collisions = sum(comb(d, 2) for d in degrees)
    assert len(pivots)*(edges+collisions)**2 >= edges**3
    return len(pivots)


def pair_key(a, b):
    return a ^ b, a & b


def combinatorics():
    checks = 0
    for height in (2, 3):
        for rows in product(range(8), repeat=height):
            rank_check(rows, 3)
            checks += 1
    for mask in range(256):
        points = [v for v in range(8) if (mask >> v) & 1]
        sums = Counter(pair_key(a, b) for a in points for b in points)
        assert sum(v*v for v in sums.values())**4 <= len(points)**11
    print("binary rank checks, energy subsets", checks, 256)
    for t in (2, 3):
        size = 2**t
        events = [(i*size+j, i*size+k) for i in range(size)
                  for j, k in combinations(range(size), 2)]
        events += [(j*size+i, k*size+i) for i in range(size)
                   for j, k in combinations(range(size), 2)]
        count = 0
        for (a, b), (c, d) in combinations(events, 2):
            if a in (c, d) or b in (c, d):
                continue
            count += 2*int(pair_key(a, b) == pair_key(c, d)
                           or pair_key(a, c) == pair_key(b, d)
                           or pair_key(a, d) == pair_key(b, c))
        assert count == dependent(t)
        print("dimension, dependent collision pairs", t, count)


def dilate(index, j):
    return sum(1 << (j*i) for i in range(index.bit_length()) if index & (1 << i))


def mask_parts(t, params, q):
    entries = []
    for v in range(2**t):
        front = v+q*params[5]*dilate(v, 5)
        back = 0
        for j in range(2, 5):
            stretch = 1 << (j*t)
            z, rem = divmod(params[j], stretch+1)
            front += q*(z+rem)*dilate(v, j)
            back += q*stretch*z*dilate(v, j)
        entries.append((front, back))
    return entries


def section_check(steps, bits, endpoint, field, alpha):
    # A sparse dictionary records the original low class and its residual shift.
    states = {0: (0, 1)}
    for i, direction in enumerate(steps):
        digit = (endpoint >> i) & 1
        depth = 1 << i
        moved = {}
        for residue, (shift, weight) in states.items():
            for included in (0, 1):
                offset = shift+included*(direction//depth)
                bit = (digit-offset) % 2
                key = residue+depth*bit
                value = field.mul(weight, field.power(alpha, included*depth))
                assert key not in moved
                moved[key] = ((offset+bit-digit)//2, value)
        states = moved
        for v in range(2*depth):
            address = sum(d for j, d in enumerate(steps[:i+1]) if v & (1 << j))
            residue = (endpoint-address) % (2*depth)
            shift = endpoint//(2*depth)-(endpoint-address)//(2*depth)
            assert states[residue] == (shift, field.power(alpha, v))
        if steps[0] > 1:
            assert len({shift for shift, _ in states.values()}) == 2*depth
    word = 0
    for residue, (shift, weight) in states.items():
        index = residue+len(states)*(endpoint//len(states)-shift)
        if bits[index]:
            word ^= weight
    return word


def toy(t, a):
    field = Circle(t) if t % 2 else Circle(5)
    size = 1 << t
    q = size*((1 << (field.degree//2))+1)
    tags = powers(field, 2, size)
    d = 1 << a
    m = 15*d
    base = 8*m+d*(2*pow(d, -1, 15) % 15)-1
    stats = Counter()
    for choice in range(4):
        params = {j: [0, 1, (1 << (j*t))+1, (1 << (j*t))+j][choice] for j in range(2, 5)}
        params[5] = choice % 2
        parts = mask_parts(t, params, q)
        offsets = [x+y for x, y in parts]
        steps = [(1 << i)+q*sum(value << (j*i) for j, value in params.items()) for i in range(t)]
        gaps = [step-sum(steps[:i]) for i, step in enumerate(steps)]
        assert min(gaps) > 0
        for i in range(1, size):
            assert offsets[i]-offsets[i-1] == gaps[(i & -i).bit_length()-1]
        bits = {}
        rows = []
        for x, _ in parts:
            row = 0
            for j, (_, y) in enumerate(parts):
                pos = choice+x+y
                if pos not in bits:
                    label = base+pos*m
                    assert label % 24 == 7 and label % 5 == 1 and label < d**3//4
                    bits[pos] = divisor_mark(label)
                row |= bits[pos] << j
            rows.append(row)
        assert len(bits) == (size if choice < 2 else size**2)
        rank = rank_check(rows, size)
        matrix = [[row >> j & 1 for j in range(size)] for row in rows]
        assert rank == nmod_mat(matrix, 2).rank()
        stats["max rank"] = max(rank, stats["max rank"])
        stats["distinct cells"] += len(bits)
        stats["labels"] += size
        streamed = 0
        polynomial = [{0: 1}]
        for i, direction in enumerate(steps):
            old = polynomial[-1]
            polynomial.append(old | {p+direction: field.mul(c, tags[1 << i]) for p, c in old.items()})

        def prefix(n):
            k = n.bit_length()-1
            rest = n-(1 << k)
            if not rest:
                return polynomial[k]
            shift = offsets[n-1]-offsets[2**k-1]
            left = {p+shift: field.mul(c, tags[rest]) for p, c in polynomial[k].items()}
            return left | prefix(rest)

        for v in range(size):
            streamed = step(field, streamed, bits[choice+offsets[v]])
            expected = {offsets[v]-offsets[w]: tags[v-w] for w in range(v+1)}
            assert prefix(v+1) == expected
            stats["prefixes"] += 1
        assert streamed == section_check(steps, bits, choice+offsets[-1], field, 2)
        stats["draws"] += 1
    print("toy height, dimension", a, t, dict(stats))


if __name__ == "__main__":
    prefix_checks()
    shortening()
    rank_projection()
    combinatorics()
    for t, a in ((3, 19), (4, 23), (5, 29)):
        toy(t, a)
