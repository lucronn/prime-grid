"""Small exact replays for mixed products of the finite Gaussian trace."""

from collections import Counter, defaultdict
from functools import reduce
from itertools import combinations, product
from math import comb, gcd, isqrt
from operator import and_, xor

from flint import arb, ctx

import prime_norm_window_chirp as ch


def xor_all(values):
    return reduce(xor, values, 0)


def projected_product(left, right, g, capacity):
    """Trace of left times right^4. Match residues before taking the product."""
    period = 3*g*capacity
    buckets = defaultdict(list)
    for i, value in left.items():
        buckets[i % g].append((i, value))
    answer = defaultdict(int)
    for t, value in right.items():
        shift = 4*ch.POSITION[value]
        for i, coefficient in buckets[-4*t % g]:
            answer[(i+4*t) % period] ^= ch.scale(coefficient, shift)
    return ch.trace(answer, g, capacity)


def split_trace(g, capacity, rows, radius, start, step, stats):
    """Check all coefficients before restricting to the target columns."""
    period = 3*g*capacity
    offset = start*pow(5, -1, period)

    def part(indices):
        terms = defaultdict(int)
        for i in indices:
            terms[(ch.triangular(i)-offset) % period] ^= 1
        return ch.row_factor(terms, step, (rows-1)//5, period)

    reference = ch.response(g, capacity, rows, radius, start, step)
    mid = radius//2
    for left, right, ternary in (
        (range(mid), range(mid, radius), False),
        (range(1, radius, 3), (i for i in range(radius) if i % 3 != 1), True),
    ):
        halves = part(left), part(right)
        aa, ab, ba, bb = (projected_product(a, b, g, capacity)
                          for a, b in product(halves, repeat=2))
        assert [xor_all(r) for r in zip(aa, ab, ba, bb)] == reference
        if ternary:
            # N = 1 mod 3 requires exactly one of x,y to be zero mod 3.
            assert not any(aa) and not any(bb)
            assert [a ^ b for a, b in zip(ab, ba)] == reference
        stats["full ternary" if ternary else "full dyadic"] += len(reference)
    return reference


def tags(mask, rows, width):
    """Pack the marked rows of each requested column using the actual field."""
    out = [0]*width
    while mask:
        bit = mask & -mask
        column, row = divmod(bit.bit_length()-1, rows)
        out[column] ^= ch.TAGS[row]
        mask ^= bit
    return out


def split_panel(g, d, rows, a, b, width, radius, capacity, stats):
    start = (d-1)//2+d*a
    step = d*b
    assert 0 <= start <= start+(rows-1)*step < 2*g
    assert 5+8*(start+(rows-1)*step+width*g) < 4*radius**2
    assert 5*ch.triangular(radius-1) < 2*g*capacity and width < capacity-1
    answer = split_trace(g, capacity, rows, radius, start, step, stats)[1:width+1]

    # Each bit is a distinct slot, including when the slope is zero.
    targets = defaultdict(int)
    pairs = []
    for u, j in product(range(rows), range(1, width+1)):
        label = 1+4*d+8*d*(a+u*b)+8*g*j
        bit = 1 << ((j-1)*rows+u)
        targets[(label-5)//8] |= bit
        for y in range(1, 1+isqrt(label)//2):
            x = isqrt(label-4*y*y)
            if x*x+4*y*y == label:
                assert x % 2 and y % 2 and bool(x % 3) != bool(y % 3)
                pairs.append((x//2, y//2, bit))
    marked = xor_all(bit for _, _, bit in pairs)
    assert tags(marked, rows, width) == answer
    stats["labels"] += rows*width
    stats["representations"] += len(pairs)
    stats["odd labels"] += marked.bit_count()
    for endpoint in (0, radius-1):
        truncated = xor_all(bit for i, t, bit in pairs if endpoint not in (i, t))
        stats["drop first" if not endpoint else "drop last"] += (
            tags(truncated, rows, width) != answer
        )

    children = None
    for depth in range(radius.bit_length()):
        side = 1 << depth
        blocks = [[ch.triangular(p)+p*i+ch.triangular(i) for i in range(side)]
                  for p in range(0, radius, side)]
        direct = defaultdict(int)
        for i, t, bit in pairs:
            direct[i//side, t//side] ^= bit
        matrix = {}
        occupied = set()
        for p, q in product(range(len(blocks)), repeat=2):
            value = 0
            for left, right in product(blocks[p], blocks[q]):
                hits = targets.get(left+4*right)
                if hits:
                    occupied.add((p, q))
                    value ^= hits
            assert value == direct[p, q]
            matrix[p, q] = value
            stats["ordered"] += 1
            if children is not None:
                assert value == xor_all(children[2*p+i, 2*q+t]
                                        for i, t in product(range(2), repeat=2))
                stats["parents"] += 1
        diagonal = xor_all(matrix[p, p] for p in range(len(blocks)))
        if side == 1:
            assert not diagonal
        mixed = one_way = 0
        for p, q in combinations(range(len(blocks)), 2):
            forward, reverse = matrix[p, q], matrix[q, p]
            mixed ^= forward ^ reverse
            one_way ^= reverse
            stats["mixed"] += 1
            stats["occupied"] += (p, q) in occupied or (q, p) in occupied
            stats["nonzero"] += bool(forward ^ reverse)
            stats["opposing cancellations"] += (forward & reverse).bit_count()
            stats["cancelled groups"] += bool(forward) and forward == reverse
        assert diagonal ^ mixed == marked
        assert tags(diagonal ^ mixed, rows, width) == answer
        stats["levels"] += 1
        stats["columns"] += width
        stats["drop diagonal"] += sum(bool(x) for x in tags(diagonal, rows, width))
        stats["drop direction"] += sum(bool(x) for x in tags(mixed ^ one_way, rows, width))
        children = matrix


def splits():
    stats = Counter()
    for panel in (
        (27, 3, 16, 1, 0, 2, 16, 27),
        (81, 3, 16, 10, 0, 1, 16, 9),   # x = 1
        (81, 3, 16, 14, 0, 1, 16, 9),   # x = 31
        (81, 3, 16, 21, 0, 1, 32, 27),  # N = 1165, opposite orientations cancel
        (81, 3, 16, 25, 1, 4, 32, 27),
        (243, 9, 16, 14, 1, 4, 64, 27),
        (729, 9, 16, 80, 2, 8, 128, 81),
        (729, 3, 256, 1, 1, 1, 64, 9),
    ):
        split_panel(*panel, stats)
    for key in ("drop first", "drop last", "drop direction", "drop diagonal",
                "opposing cancellations", "cancelled groups"):
        assert stats[key]
    print("splits", dict(stats))


def displacements():
    stats = Counter()
    for d in (3, 9, 27, 81):
        circle = [(x, y) for x, y in product(range(d), repeat=2)
                  if (x*x+4*y*y) % d == 1]
        assert len(circle) == 4*d//3
        shifts = Counter(((x-u) % d, (y-v) % d)
                         for (x, y), (u, v) in product(circle, repeat=2))
        for h, k in product(range(1-d, d), repeat=2):
            if not (h or k):
                continue
            scale = gcd(d, h, k)
            a = (h//scale)**2+4*(k//scale)**2
            assert a % 3
            modulus = d//scale
            target = a*(1-scale*scale*a)
            roots = sum((4*t*t-target) % modulus == 0 for t in range(modulus))
            count = shifts[2*h % d, 2*k % d]
            assert count == scale*roots
            assert roots**2 <= 4*gcd(target, modulus)
            stats["scaled" if scale > 1 else "primitive"] += 1
            stats["singular"] += target % 3 == 0
        for side in range(isqrt(d)+1, d):
            total = sum(shifts[2*h % d, 2*k % d]
                        for h, k in product(range(1-side, side), repeat=2) if h or k)
            assert total < 128*side**2
            stats["displacement moments"] += 1

        # Repeated integer norms. T can be integral even when T/4 is not.
        sites = defaultdict(list)
        for x, y in product(range(1, 512, 2), repeat=2):
            norm = x*x+4*y*y
            if norm % d != 1:
                continue
            for u, v in sites[norm]:
                h, k = (x-u)//2, (y-v)//2
                length = gcd(h, k)
                h, k = h//length, k//length
                a = h*h+4*k*k
                t, rem = divmod(4*(y*h-x*k), a)
                assert not rem and x == length*h-k*t and 4*y == 4*length*k+h*t
                assert 4*norm == a*(4*length*length+t*t)
                stats["secants"] += 1
                stats["fractional"] += bool(t % 4)
            sites[norm].append((x, y))
    assert stats["singular"] and stats["fractional"]
    print("displacements", dict(stats))


def divisor_loads():
    limit = 100_000
    tau = [0]*(limit+1)
    for d in range(1, limit+1):
        for n in range(d, limit+1, d):
            tau[n] += 1
    short = [0]*(limit+1)
    for d in range(1, isqrt(limit)+1):
        weight = tau[d]**3
        for n in range(d*d, limit+1, d):
            short[n] += weight
    assert all(tau[n]**2 <= 16*short[n] for n in range(1, limit+1))
    assert all((e+1)**3 <= comb(e+7, 7) for e in range(1, 512))
    counts = Counter(x*x+4*y*y for x in range(1, isqrt(limit)+1, 2)
                     for y in range(1, isqrt(limit-x*x)//2+1, 2))
    for d in (3, 9, 27, 81):
        labels = range(1, limit+1, d)
        assert sum(counts[n]**2 for n in labels) <= sum(tau[n]**2 for n in labels)
    print("divisor estimates", limit, "prime powers", 511)


def rank_tests():
    """Symmetric tiles inside one earlier split, in column one over every anchor."""
    g, d = 3**11, 9
    period = g//d
    center, strip = 320, 16
    right = range(center+strip, center+2*strip)
    left = range(center-2*strip, center-strip)
    assert center % (8*strip) == 4*strip
    events = []
    for i, t in product(right, left):
        for x, y in ((2*i+1, 2*t+1), (2*t+1, 2*i+1)):
            anchor, rem = divmod(x*x+4*y*y-1-4*d-8*g, 8*d)
            if not rem:
                assert 3*255 <= anchor < period
                events.append((i, t, anchor))
    # Recover the same addresses from both triangular products. The quotient
    # must lie at column one, even after subtracting the largest row shift.
    coefficients = []
    for i, t in product(right, left):
        for p, q in ((i, t), (t, i)):
            power = ch.triangular(p)+4*ch.triangular(q)
            position, rem = divmod(power-(d-1)//2, d)
            if not rem:
                column, anchor = divmod(position, period)
                assert column == 1
                coefficients.append((i, t, anchor))
    assert events == coefficients
    # Nonzero bit 2 for the physical repeated-row sum. Bit 0 gives a zero control.
    repeated = xor_all(ch.TAGS[:ch.ROWS])
    assert repeated == 130564
    stats = Counter()
    ranks = []
    for side in (1, 2, 4, 8, 16):
        masks = defaultdict(int)
        loads = Counter()
        occupancy = Counter()
        for i, t, anchor in coefficients:
            key = i//side, t//side
            masks[key] ^= 1 << anchor
            loads[anchor] += 1
            occupancy[key] += 1
        rank = ch.binary_rank(masks.values())
        assert rank and rank*max(loads.values()) >= sum(bool(m) for m in masks.values())
        assert len(events)**2 <= len(masks)*sum(n*n for n in occupancy.values())
        ranks.append(rank)
        for slope, bit in ((0, 0), (0, 2), (1, 2), (3, 2)):
            rows = [(0, repeated)] if not slope else list(enumerate(ch.TAGS[:256]))
            taps = [u*slope for u, tag in rows if tag & (1 << bit)]
            filtered = {key: xor_all(mask >> shift for shift in taps)
                        for key, mask in masks.items()}
            # Direct evaluation of the tag at each occupied address, including
            # cancellations. All remaining positions in the packed tape are zero.
            by_row = defaultdict(int)
            for i, t, anchor in events:
                for u, tag in rows:
                    by_row[i//side, t//side, anchor-u*slope] ^= tag
            direct = defaultdict(int)
            for (p, q, anchor), tag in by_row.items():
                if tag & (1 << bit):
                    direct[p, q] |= 1 << anchor
            assert all(mask == direct[key] for key, mask in filtered.items())
            assert ch.binary_rank(filtered.values()) == (rank if taps else 0)
            stats["filtered matrices"] += 1
            stats["anchor columns"] += period*len(masks)
    # Boolean observations have at most the squarefree monomial dimension at
    # bounded degree. Check equality for unrestricted bits on a complete cube.
    for bits in range(1, 9):
        variables = [sum(1 << x for x in range(1 << bits) if x & (1 << b))
                     for b in range(bits)]
        for degree in range(1, min(4, bits)+1):
            products = [(1 << (1 << bits))-1]
            for size in range(1, degree+1):
                products.extend(reduce(and_, factors) for factors in combinations(variables, size))
            assert ch.binary_rank(products) == sum(comb(bits, i) for i in range(degree+1))
            stats["Boolean ranks"] += 1
    print("single-column sites", len(events), "ranks", ranks, dict(stats))


def sweep_tests():
    stats = Counter()
    for d in (3, 9, 27):
        g = 243*d
        side = d//3
        cap = 3*isqrt(g)
        by_site = {}
        for i, t in product(range(cap), repeat=2):
            energy = ch.triangular(i)+4*ch.triangular(t)
            key, rem = divmod(energy-(d-1)//2, d)
            if not rem:
                by_site[i, t] = key % (g//d)
        for start in (0, cap//3, cap//2):
            for jump in (1, 3, 11, cap-1):
                path = [(a*jump % cap, (start+a*jump//2) % cap) for a in range(g//d)]
                movement = 0
                clusters = 1
                last = path[0]
                within = 0
                touched = set()
                hits = 0
                for a, point in enumerate(path):
                    distance = max(abs(x-y) for x, y in zip(last, point))
                    movement += distance
                    within += distance
                    if within >= d:
                        clusters += 1
                        within = 0
                    last = point
                    cells = [(point[0]+i, point[1]+t) for i, t in product(range(side), repeat=2)]
                    touched.update(p for p in cells if p in by_site)
                    hits += any(by_site.get(p) == a for p in cells)
                assert hits <= len(touched) <= 12*d*clusters
                assert clusters <= 1+movement//d
                stats["paths"] += 1
                stats["hits"] += hits
                stats["over budget"] += movement > 10*cap
        for width in (1, 2, 4, 8, 16):
            count = sum(abs(i-t) < width for i, t in by_site)
            assert count <= 4*width*(cap//d+1)
            stats["diagonal bounds"] += 1
    assert stats["hits"] and stats["over budget"]
    print("sweeps", dict(stats))


def physical():
    ctx.prec = 160
    log_three = arb(3).log()/arb(2).log()
    g_bits = ch.G_EXP*log_three
    d_bits = ch.D_EXP*log_three
    radius_bits = 166_096_411
    ratio = ((2*radius_bits-g_bits)*arb(2).log()).exp()
    assert 9352 < ratio < 9353
    assert 2**-20 * 16 * ratio < arb(".15")
    assert 3*(arb(2).sqrt()+1) < 8
    assert 8+32/(arb(3).sqrt()-1)+16/(1-1/arb(3).sqrt())+9+2 < 128
    for side in (83_048_205, 83_048_206):
        assert d_bits/2 < side < d_bits
        assert radius_bits-20-d_bits > 10
        site_bits = 2*(radius_bits-20)-d_bits
        assert max(4+2*side, 9+radius_bits+side+27-d_bits/2) < site_bits-4
        assert 2*(radius_bits-side)-320 >= 166_096_090
    assert 1+(radius_bits+1)*arb(2).log() < 2**27
    assert 669222*2**67+221245434 < 2**87
    assert 87*2**20+21 < 166_096_090
    assert g_bits-d_bits-49_000_000 > 172_245_433
    assert radius_bits+67+16+6-172_245_433 == -6_148_933
    omitted = 4*ch.ROWS*ratio*(1+arb(2)**-100)/2**40
    assert omitted < arb(".00223")
    raw = arb.pi()*ch.ROWS*ch.COLUMNS/3
    assert raw < 281_104_953
    assert arb(".63466751")-omitted-281_104_953/arb(2)**32 > arb(".5669")
    print("physical ratio, diagonal loss, mean raw", float(ratio), float(omitted), float(raw))


if __name__ == "__main__":
    physical()
    splits()
    displacements()
    divisor_loads()
    rank_tests()
    sweep_tests()
