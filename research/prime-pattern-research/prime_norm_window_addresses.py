"""Small exact address selectors on the TF25 signed-norm model."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd

from flint import arb, ctx, fmpz

from prime_norm_half_jump import first, second
from prime_norm_prefix import H as E
from prime_norm_window_crt import centered
from prime_norm_window_permutations import sites


def direct_bound(features, bits, visible=0):
    """Conditional selection upper bound, using fixed c, b and end words."""
    length = 117_522_239-visible
    run_bits = (length-bits)//(features+1)
    assert run_bits >= 100
    # Use the larger possible step-bit count for the totient penalty.
    step_bits = 117_698_471-visible-run_bits
    penalty = (arb(step_bits)/(25*2**25)).exp()
    mean_log = run_bits*arb(2).log()-arb(4*features+2).log()
    return 2*penalty/(arb(".03240017066179")*mean_log)


def prices():
    with ctx.workprec(160):
        unselected = 1/(arb(".03240017180909")*(E-31)*arb(2).log())-arb(2)**(-180)
        for k, q, visible in ((1, 512, 0), (2, 1024, 0), (25, 25, 0), (512, 512, 0),
                              (4096, 4096, 0), (16384, 16384, 0),
                              (1, 512, 30_000_000), (512, 512, 30_000_000)):
            price = direct_bound(k, q, visible)
            insufficient = int((1/(2*price)).floor().unique_fmpz())
            assert insufficient*price < arb(".5") <= (insufficient+1)*price
            if k == 1 and not visible:
                assert price/unselected < 15
            if k == 16384:
                assert price/unselected < 111000
            print("affine features, bits, ends, prime cap, ratio, insufficient, extra bits",
                  k, q, visible, float(price), float(price/unselected), insufficient,
                  insufficient.bit_length()-1)
        for target in (10, 100, 1000, 10000, 111000):
            low, high = 0, 20_000
            while high-low > 1:
                mid = (low+high)//2
                if direct_bound(mid, mid)/unselected < target:
                    low = mid
                else:
                    high = mid
            assert direct_bound(high, high)/unselected >= target
            if low:
                assert direct_bound(low, low)/unselected < target
            print("binary features, target, last passing", target, low)
    for q, runs, resize in ((512, 1, 0), (512, 512, 0), (1024, 1, 223), (512, 64, 0)):
        diagonal = 25+67+q-512-443-resize
        cross = Q(50+67+36+10+1+runs-512+resize, 2)
        print("window bits, runs, resize, diagonal, cross", q, runs, resize, diagonal, float(cross))
    assert 128*(4+12*(1+33_740_000))+6 < 2**36
    for u, q, h, eta in ((27_000_000, 13_500_000, 13_500_000, 120),
                          (30_000_000, 22_000_000, 8_000_000, 140)):
        p = 117_521_799-4
        excess = max(0, E//2-19+2*u+q-2*p)
        assert excess <= u
        assert q+h <= 442+u and h+eta+Q(excess, 2) <= 442+Q(u, 2)
        assert 4+3*2**14+1536 < 2**16
        print("mixed cut, extra row bits, bad sites", u, excess,
              42-2*eta+(28 if excess else 0))


def projected(features, a):
    return tuple((slope*a+offset) % modulus*levels//modulus
                 for slope, offset, modulus, levels in features)


def near_step(features, run):
    bins = [(slope, 0, modulus, run*levels) for slope, _, modulus, levels in features]
    seen = {}
    limit = 1
    for _, _, _, length in bins:
        limit *= length
    for a in range(limit+1):
        key = projected(bins, a)
        if key in seen:
            step = a-seen[key]
            for slope, _, modulus, levels in features:
                assert abs(centered(step*slope, modulus))*levels*run < modulus
            return step
        seen[key] = a
    raise AssertionError("pigeonhole")


def bit_cost(products, k, smooth):
    """Count observed positions in dilated bit windows after removing powers of two."""
    masks = defaultdict(set)
    for multiplier, start, stop in products:
        if not multiplier:
            continue
        shift = (abs(multiplier) & -abs(multiplier)).bit_length()-1
        odd = abs(multiplier) >> shift
        masks[odd].update(range(max(0, start-shift-smooth), max(0, stop-shift)))
    cost, threshold = min((t+sum(sum(i >= t for i in mask) for mask in masks.values()), t)
                          for t in range(k+1))
    return cost, threshold, masks


def bucket_controls():
    stats = Counter()
    for bits in (6, 7, 8):
        size = 2**bits
        for smooth in range(1, bits//2+1):
            for low in range(bits-1):
                products = ((-6, low, low+2), (3, bits-2, bits), (5, 0, 1))
                cost, threshold, masks = bit_cost(products, bits, smooth)
                if cost+smooth > bits:
                    stats["too wide"] += 1
                    continue
                seen = {}
                for a in range(2**cost+1):
                    key = (a % (2**threshold),
                           tuple((odd*a >> j) & 1 for odd in masks for j in sorted(masks[odd])
                                 if j >= threshold))
                    if key in seen:
                        d = a-seen[key]
                        break
                    seen[key] = a
                for u, h, end in products:
                    assert abs(centered(u*d, 2**end))*2**smooth < 2**h
                stats["merged"] += cost < 5+3*smooth
                stats["shared low"] += threshold > 0
    print("dilated bits", dict(stats))


def selection_controls():
    stats = Counter()
    for bits in (6, 7, 8):
        size = 2**bits
        slots = 8
        flags = [bool(fmpz(127+480*x).is_prime()) for x in range(size)]
        for mult in (0, 1, 2, -3, 5, 14, size//2-1):
            for offset in range(bits):
                width = 1+offset % 2
                single = (mult, 3-size//2, 2**(offset+1), 2**width)
                for features in ((single,), (single, (11, -9, size+1, 2))):
                    q = width+len(features)-1
                    run = 2**((bits-q)//(len(features)+1))
                    step = near_step(features, run)
                    assert step*run <= size
                    observed = [projected(features, a) for a in range(size)]
                    groups = defaultdict(list)
                    for a, key in enumerate(observed):
                        groups[key].append(a)
                    for slope in (1, 3, size-1):
                        policy = {}
                        optimal = 0
                        for key, row in groups.items():
                            counts = [sum(flags[(a+slope*j) % size] for a in row) for j in range(slots)]
                            policy[key] = counts.index(max(counts))
                            optimal += max(counts)
                        pieces = []
                        runs = 0
                        for r in range(step):
                            previous = None
                            for a in range(r, size, step):
                                key = observed[a]
                                x = (a+slope*policy[key]) % size
                                if previous != key or x < pieces[-1][-1]:
                                    runs += previous != key
                                    pieces.append([])
                                pieces[-1].append(x)
                                previous = key
                        assert runs*run <= (2*len(features)+1)*size
                        assert len(pieces) <= 2*runs
                        assert sum(map(len, pieces)) == size
                        for row in pieces:
                            assert all(b-a == step for a, b in zip(row, row[1:]))
                        assert sum(flags[x] for row in pieces for x in row) == optimal
                        full = sum(any(flags[(a+slope*j) % size] for j in range(slots))
                                   for a in range(size))
                        stats["draws"] += size
                        stats["panels"] += 1
                        stats["nonunit"] += gcd(step, size) > 1
                        stats["runs"] += runs
                        stats["wraps"] += len(pieces)-runs
                        stats["table hits"] += optimal
                        stats["full information"] += full
                        stats["all one slot"] += sum(flags)
    assert stats["wraps"] and stats["nonunit"] and stats["table hits"] < stats["full information"]
    print("selection", dict(stats))


def physical_panel(side, depth, wheel):
    """Enumerate only small signed boxes, with the low proof residue already imposed."""
    size = 1 << (side.bit_length()-wheel.bit_length())
    jump = 32*side*wheel
    origin = jump*size
    inverse = {second(t) % depth: t for t in range(depth)}
    labels = defaultdict(list)
    for z in range(-2*side, 2*side):
        t0 = inverse[(depth//2-1-first(z)) % depth]
        for t in range(t0-side//2, side//2, depth):
            label = 32*(first(z)+second(t))+31
            assert label % (32*depth) == 16*depth-1
            if not origin <= label < 2*origin:
                continue
            if any(wheel % p == 0 and label % p != residue
                   for p, residue in ((3, 1), (5, 2), (7, 3))):
                continue
            x, c = divmod(label-origin, jump)
            labels[c].append((x, z, t))
    return size, labels


def displacement():
    stats = Counter()
    for side, depth, wheel in ((64, 16, 3), (128, 16, 15), (256, 64, 3),
                               (512, 32, 15), (512, 32, 105)):
        size, labels = physical_panel(side, depth, wheel)
        for cut in sorted({1, 2, depth//4, depth}):
            chart_width = side//cut
            counts = Counter()
            checks = Counter()
            for c, row in labels.items():
                for (a, z, t), (b, zz, tt) in product(row, repeat=2):
                    if (z-zz) % cut or (z == zz and t == tt):
                        continue
                    assert (tt-t) % cut == 0
                    u, v = (zz-z)//cut, (tt-t)//cut
                    assert (4*z+1+2*cut*u)*u+(48*t+9+24*cut*v)*v == chart_width*wheel*(b-a)
                    if v:
                        assert u and u & -u == v & -v
                        low = z % cut
                        counts[b-a, u, v, low] += 1
                    else:
                        assert u % chart_width == 0
                        stats["horizontal"] += 1
                    checks[b-a] += 1
                    stats["same label"] += a == b
                    stats["wide"] += abs(a-b) >= size//2
                    stats["negative"] += a > b
            charts = Counter()
            for (delta, u, v, low), count in counts.items():
                charts[delta, u, v] += 1
                spacing = max(abs(u), abs(v))//gcd(u, v)
                assert (count-1)*spacing <= 12*chart_width
                stats["common divisor"] += gcd(u, v) > 2
                stats["lines"] += 1
            assert all(count <= 4 for count in charts.values())
            assert all(count <= 2**36*chart_width**2 for count in checks.values())
            stats["shifts"] += len(checks)
            stats["ordered pairs"] += checks.total()
    assert all(stats[k] for k in ("horizontal", "same label", "wide", "negative", "common divisor"))
    print("displacement", dict(stats))


def mixed_cells():
    stats = Counter()
    for side, depth, wheel, cut in ((64, 32, 3, 16), (128, 32, 3, 16),
                                    (256, 64, 15, 32), (256, 128, 3, 32)):
        size, labels = physical_panel(side, depth, wheel)
        width = side//cut
        factor = depth//cut
        inverse = {second(t) % cut: t for t in range(cut)}
        for observed in (1, 2, 4, 8, 16):
            extra = max(1, width*observed//cut)
            if observed > size or extra > factor*4:
                continue
            for z0 in range(cut):
                t0 = inverse[(depth//2-1-first(z0)) % cut]
                a, b = 4*z0+1, 48*t0+9
                slope = -a*pow(b, -1, width*observed) % (width*observed)
                lows = [(r, w) for r, w in product(range(factor), repeat=2)
                        if (a*r+b*w) % factor == 0]
                for u0, v0 in ((1, 1), (-1, 3), (3, -5)):
                    step = extra//gcd(extra, 4)
                    joint = {(r, w) for r, w in lows if (u0*r+12*v0*w) % step == 0}
                    scaled = {(step*r, step*w) for r, w in product(range(factor//step), repeat=2)
                              if (a*r+b*w) % (factor//step) == 0}
                    assert joint == scaled
                    stats["kernels"] += 1
                    stats["strict refinements"] += len(joint) < len(lows)
                for u in range(1, width):
                    for v in range(1-width, width):
                        if not v or u & -u != v & -v:
                            continue
                        valuation = v & -v
                        modulus = width*observed//valuation
                        for r, w in lows:
                            lhs = a*u+b*v+cut*(2*u*u+24*v*v+4*u*r+48*v*w)
                            if lhs % (width*observed):
                                continue
                            assert (v//valuation-slope*(u//valuation)) % min(modulus, cut) == 0
                            stats["beyond ordinary"] += (v-slope*u) % (width*observed) != 0
            for high in (1, 2, 4):
                if high*observed > size:
                    continue
                for row in labels.values():
                    for (x, z, t), (xx, zz, tt) in combinations(row, 2):
                        if (z-zz) % cut or (x-xx) % observed or x*high//size != xx*high//size:
                            continue
                        energy = first(z)+second(t)
                        change = first(zz)+second(tt)-energy
                        assert change == side*wheel*(xx-x)
                        assert abs(change)*high < 2*side**2
                        assert (change//cut) % (width*observed*wheel) == 0
                        stats["strip pairs"] += 1
                stats["end panels"] += 1
    assert stats["strict refinements"] and stats["beyond ordinary"] and stats["strip pairs"]
    print("mixed words", dict(stats))


def projection_controls():
    stats = Counter()
    for bits in (4, 5, 6):
        size = 2**bits
        for a, b in product((0, 1, 3, -4, size-1), (0, 1, size//2+1)):
            for low in range(bits-1):
                masks = ((a, b, 2**(low+2), 4), (5, size-1, size+3, 3))
                for features in (masks[:1], masks):
                    cells = defaultdict(list)
                    for x in range(size):
                        cells[projected(features, x)].append(x)
                    differences = {x-y for group in cells.values() for x, y in product(group, repeat=2)}
                    assert len(differences)*len(cells) <= 3**(len(features)+1)*size
                    if len(features) == 1 and a % 2:
                        assert len(differences) <= 4*size//4
                    stats["codes"] += 1
                    stats["noninvertible"] += a % 2 == 0
                    stats["uneven"] += len(set(map(len, cells.values()))) > 1
    for side, depth, wheel in ((64, 16, 3), (128, 32, 15), (256, 32, 3)):
        size, panels = physical_panel(side, depth, wheel)
        stride = 8
        for slope, offset in product((1, 3, size-1), range(size.bit_length()-1)):
            counts = Counter()
            hits = pair_total = 0
            differences = set()
            for c, row in panels.items():
                groups = defaultdict(Counter)
                for x, z, t in row:
                    key = (x*slope+c) % size >> offset & 3
                    groups[key][t % stride] += 1
                choices = {key: group.most_common(1)[0][0] for key, group in groups.items()}
                for x, z, t in row:
                    key = (x*slope+c) % size >> offset & 3
                    if t % stride == choices[key]:
                        counts[c, z % depth, key] += 1
                        hits += 1
                for x, xx in product(range(size), repeat=2):
                    if ((x*slope+c) % size >> offset & 3) == ((xx*slope+c) % size >> offset & 3):
                        differences.add(xx-x)
                for (x, z, t), (xx, zz, tt) in product(row, repeat=2):
                    if (z-zz) % depth == 0 and (z, t) != (zz, tt) and xx-x in differences:
                        pair_total += 1
            cells = len(panels)*4*(depth//stride)
            assert len(counts) <= cells
            assert sum(n*(n-1) for n in counts.values()) <= pair_total
            assert hits**2 <= cells*(hits+pair_total)
            stats["trained tables"] += 1
            stats["selected sites"] += hits
    print("projections", dict(stats))



def adaptive_price():
    with ctx.workprec(160):
        log2 = arb(2).log()
        log_cut = 26*log2
        mertens = arb("1.782")*log_cut*(1+1/(2*log_cut**2))
        ratio = mertens/(1-arb(117_698_471)/(26*(2**26-1)))
        assert ratio < arb("34.491")
        rank = 16_385
        assert 9*rank**4*2**32 < 2**92
        loss = 16_385+rank*(7079+92)-117_522_239
        assert loss == -9019
        cap = 69/(7079*log2)+arb(2)**(-32)+arb(2)**loss
        baseline = 1/(arb(".03240017180909")*(E-31)*log2)-arb(2)**(-180)
        assert cap < arb(".014063") and cap/baseline < 111000
        print("adaptive, step ratio, cap, ratio to baseline", float(ratio), float(cap),
              float(cap/baseline))
        for milliseconds in (0, 1):
            path = 546_863_815*Q("0.0066899224")+761_534_824*Q(milliseconds, 1000)
            available = (365-75)*86400-3*3600-60-4*Q(1, 1000)*2**25
            attempts = available//path-1
            perfect = 365*86400//path-1
            assert perfect*cap < arb(".10")
            print("linear ms, path s, charged attempts, cap, perfect attempts, cap, spare s",
                  milliseconds, float(path), attempts, float(attempts*cap),
                  perfect, float(perfect*cap), int(available-2*path))


def adaptive_controls():
    stats = Counter()
    for bits in (6, 7, 8):
        size = 1 << bits
        flags = [bool(fmpz(127+480*x).is_prime()) for x in range(size)]
        for seed in range(8):
            by_path = defaultdict(list)
            for x in range(size):
                code, lift = 1, [x]
                for i in range(3):
                    slope, offset = (-1)**code*(2*seed+code), 11-code*seed
                    modulus = size+2*i+1
                    threshold = 1+(17*code+seed) % (modulus-1)
                    z, residual = divmod(slope*x+offset, modulus)
                    bit = int(residual >= threshold)
                    lo, hi = (threshold, modulus) if bit else (0, threshold)
                    assert z*modulus+lo <= slope*x+offset < z*modulus+hi
                    code = 2*code+bit
                    lift.append(z)
                by_path[code].append(tuple(lift))
            assert sum(map(len, by_path.values())) == size
            for row in by_path.values():
                j = max(range(8), key=lambda t: sum(flags[(a[0]+13*t) % size] for a in row))
                shift = 13*j % size
                halves = defaultdict(set)
                for point in row:
                    halves[(point[0]+shift)//size].add(point)
                stats["wraps"] += len(halves)-1
                for points in halves.values():
                    for left, right in combinations(sorted(points), 2):
                        delta = tuple(y-x for x, y in zip(left, right))
                        length = gcd(*delta)
                        if length < 2:
                            continue
                        for i in range(1, length):
                            mid = tuple(x+i*d//length for x, d in zip(left, delta))
                            assert mid in points
                            assert (mid[0]+shift) % size == (left[0]+shift) % size+i*delta[0]//length
                            stats["interior"] += 1
                stats["leaves"] += 1
            stats["inputs"] += size
    assert stats["wraps"] and stats["interior"]
    print("adaptive lifts", dict(stats))


def residue_controls():
    stats = Counter()
    for side, depth, wheel in ((64, 16, 3), (128, 32, 15), (256, 32, 3)):
        size, labels = physical_panel(side, depth, wheel)
        for c, row in labels.items():
            for p in (11, 13, 17):
                roots = defaultdict(set)
                for x, z, t in row:
                    roots[x % p, t % p].add(z % p)
                assert all(len(bucket) <= 2 for bucket in roots.values())
                stats["split roots"] += sum(len(bucket) == 2 for bucket in roots.values())
            for x, group in group_sites(row).items():
                label = 32*side*wheel*(size+x)+c
                expected = {(((-1)**(i % 2)*(6*i+1)-1)//4, t)
                            for i, t in sites((label-31)//96)}
                assert expected == group
                for (z, t), (zz, tt) in combinations(group, 2):
                    a, v = zz-z, tt-t
                    common = gcd(a, v)
                    u, v = a//common, v//common
                    rho = gcd(u, 3)
                    ell, rem = divmod((4*z+1+2*common*u)*rho, 3*v)
                    assert not rem
                    norm = (u*u+12*v*v)*(3*ell**2+16*rho**2*common**2)
                    assert norm == rho*rho*label
                    assert norm % (32*depth) == rho*rho*(16*depth-1) % (32*depth)
                    assert (norm+rho*rho) % (32*depth) != 0
                    stats["repeated pairs"] += 1
                stats["labels"] += 1
            for shift in (1, size//2+1, size-1):
                for parts in (2, 4, 8):
                    buckets = defaultdict(set)
                    for x in range(size):
                        high = (x-shift) % size*parts//size
                        buckets[high].add(x*parts//size)
                    assert all(len(values) <= 2 for values in buckets.values())
                    stats["carry splits"] += sum(len(values) == 2 for values in buckets.values())
    assert stats["repeated pairs"] and stats["split roots"] and stats["carry splits"]
    print("residue controls", dict(stats))


def group_sites(row):
    groups = defaultdict(set)
    for x, z, t in row:
        groups[x].add((z, t))
    return groups



if __name__ == "__main__":
    prices()
    adaptive_price()
    selection_controls()
    bucket_controls()
    adaptive_controls()
    displacement()
    mixed_cells()
    projection_controls()
    residue_controls()
