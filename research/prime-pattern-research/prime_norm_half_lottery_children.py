"""Actual start continuations and random grouping of the ordinary row."""

from collections import Counter, defaultdict
from fractions import Fraction as Fr
from functools import reduce
from itertools import combinations, product
from math import comb, isqrt
from operator import xor
from unittest.mock import patch

from prime_norm_half_lottery_hasse import pascal
from prime_norm_half_lottery_linear import HI, LO
from prime_norm_half_lottery_pull import encode
from prime_norm_half_lottery_relabel import binary_rank, mixed_points, unaries
from prime_norm_prefix import H, LOSS
from theta_decode import Field, MODULI


def singleton(groups, limit):
    """Distinguish one mark, then count odd occupancies in the remaining boxes."""
    result = [Fr(0)]
    counts = [1]+[0]*(groups-1)
    for z in range(1, limit+1):
        score = z*sum(Fr(v, 1+j) for j, v in enumerate(counts))/groups**(z-1)
        signs = sum(Fr(sum(comb(k, j)*(groups-1-2*j)**(z-1)
                           for j in range(k+1)), 2**k) for k in range(groups))
        assert score == z*signs/groups**z
        assert 0 <= score <= 1
        result.append(score)
        updated = [0]*groups
        for odd, count in enumerate(counts):
            if odd:
                updated[odd-1] += count*odd
            if odd < groups-1:
                updated[odd+1] += count*(groups-1-odd)
        counts = updated
    return result


def minorants(scores):
    # Beyond the last assessed value, use zero credit.
    lines = [(z-1, value/z) for z, value in enumerate(scores) if z]
    lines.append((len(scores)-1, Fr(0)))
    result = {(Fr(0), Fr(0))}
    for (x, y), (u, v) in combinations(lines, 2):
        slope = (y-v)/(u-x)
        if slope < 0:
            continue
        intercept = y+slope*x
        if all(intercept <= b+slope*a for a, b in lines):
            result.add((intercept, slope))
    return result


def prices(width):
    n = 2**width
    low = 1/(Fr(".03240017180909")*(H-33)*HI)-Fr(1, 2**201)
    high = 1/(Fr(".03240017066179")*(H-34)*LO)+Fr(1, 2**201)
    pair = high**2+Fr(1, 2**222)
    extra = n*(high*(H-34)/(H-290)/2**25+Fr(1, 2**127))
    debit = LOSS+extra+Fr(1, 2**89)+Fr(1, 2**128)
    return n*low, n*(n-1)*pair, pair, debit


def calendar(width, bits, passes):
    n = 2**width
    base = (365-75)*86400-10800-2*546_864_323*Fr(".0066899224")
    # Reserve a full extra second for the additional random mask.
    fixed = base-1-Fr(n+bits, 1000)
    for visits in (passes*n, bits*n):
        remaining = fixed-Fr(visits, 1000)
        print("bits, passes, visits, remaining", bits, passes, visits,
              int(remaining-12049-2*761_535_842*Fr(".001")), int(remaining-2411))


def random_groups():
    stats = Counter()
    passing = []
    for d in range(1, 5):
        groups = 2**d
        scores = singleton(groups, 32)
        for z in range(1, 9):
            if groups**z > 65536:
                continue
            wins = 0
            for assignment in product(range(groups), repeat=z):
                sizes = [assignment.count(j) for j in range(groups)]
                first = next((size for size in sizes if size % 2), 0)
                wins += first == 1
            assert Fr(wins, groups**z) == scores[z]
            stats["enumerated assignments"] += groups**z
        choices = minorants(scores)
        for width in (23, 24, 25):
            n = 2**width
            mean, joint, pair, debit = prices(width)
            value, a, b = max((a*mean-b*joint, a, b) for a, b in choices)
            tight = [z for z in range(1, 33) if a*z-b*z*(z-1) == scores[z]]
            assert b >= 0 and a-32*b <= 0
            bits = groups-1+width-d
            together = groups*(width-d+1)-1
            first = None
            for e in range(4, 17):
                size = 2**e
                collision = Fr(n*(n//size-1), 2)*pair
                floor = value-debit-collision
                if width == 25 and groups == 4 and e == 8:
                    print("primary", a, b, "before collision", float(value-debit),
                          "collision", float(collision), "floor", float(floor))
                if first is None and floor > Fr(".5"):
                    first = (size, float(floor))
                    passing.append((bits, width, groups, size, together))
            print("width, groups, adaptive, joint bits, best without collision, tight, first",
                  width, groups, bits, together, float(value-debit), tight, first)
    print("exhaustive", dict(stats))
    if passing:
        print("shortest", sorted(passing))
        for bits, width, groups, size, together in sorted(passing):
            if bits == min(passing)[0] or (width, groups) == (25, 4):
                calendar(width, bits, 2)
                calendar(width, together, 1)


def grouped_masks():
    stats = Counter()
    for width in range(3, 9):
        n = 2**width
        tapes = [0, 1, 1 << (n-1), (1 << n)-1, (1 << n)//3,
                 sum(1 << i for i in range(n) if (i*i+7*i+2) % 17 < 5)]
        for d in range(1, min(width-1, 4)+1):
            g = 2**d
            for e in range(1, width-d+1):
                size = 2**e
                period = size*g
                repeats = n//period
                shifts = [(3*y+1+y//g) % g for y in range(size)]
                for j in range(g):
                    # Coefficients in the inverse-shift variable rho.
                    short = [g*y+(j ^ shifts[y]) for y in range(size)]
                    base = sum(1 << i for i in short)
                    stripes = sum(1 << (s*period) for s in range(repeats))
                    root = base*stripes
                    masks = []
                    for bit in range(e):
                        masks.append(sum(1 << i for y, i in enumerate(short) if y >> bit & 1)*stripes)
                    for bit in range(width-d-e):
                        masks.append(base*sum(1 << (s*period) for s in range(repeats) if s >> bit & 1))
                    for tape in tapes:
                        members = [i for i in range(n) if tape >> i & 1
                                   and (i % g ^ shifts[(i//g) % size]) == j]
                        assert (root & tape).bit_count() == len(members)
                        addr = sum(((tape & mask).bit_count() % 2) << bit for bit, mask in enumerate(masks))
                        assert addr == reduce(xor, (i//g for i in members), 0)
                        stats["mask checks"] += 1
                        if len(members) == 1:
                            decoded = addr*g+(j ^ shifts[addr % size])
                            assert decoded == members[0]
                            stats["singletons"] += 1
                            stats["wrong inverse"] += addr*g+j != decoded
                        stats["even nonempty"] += bool(members) and not len(members) % 2
    assert stats["wrong inverse"] and stats["even nonempty"]
    # Two marked offsets with identical x,y always travel together.
    for groups in (2, 4, 8, 16):
        assert singleton(groups, 2)[2] == 1-Fr(1, groups)
        pair = [1, 1+4*groups]
        for shift in range(groups):
            buckets = Counter((slot % groups) ^ shift for slot in pair)
            assert list(buckets.values()) == [2]
    print("factored mask controls", dict(stats))


def partial_scores(groups, z):
    """Credit an odd singleton only in the selected initial segment."""
    # For a distinguished singleton, designated earlier boxes have even counts.
    ways = [1]+[0]*(z-1)
    wins = 0
    scores = [Fr(0)]
    for k in range(groups):
        allowed = groups-1-k
        wins += z*sum(comb(z-1, t)*ways[t]*allowed**(z-1-t) for t in range(z))
        scores.append(Fr(wins, groups**z))
        ways = [sum(comb(t, q)*ways[t-q] for q in range(0, t+1, 2)) for t in range(z)]
    return scores


def truncated():
    passing = []
    tests = 0
    for d in range(1, 5):
        g = 2**d
        rows = [[Fr(0)]*(g+1)]+[partial_scores(g, z) for z in range(1, 33)]
        assert [row[-1] for row in rows] == singleton(g, 32)
        for z in range(1, 9):
            if g**z > 65536:
                continue
            earned = Counter()
            for assignment in product(range(g), repeat=z):
                counts = Counter(assignment)
                chosen = min((key for key, value in counts.items() if value % 2), default=g)
                if counts[chosen] == 1:
                    earned[chosen] += 1
            for k in range(1, g+1):
                assert Fr(sum(earned[j] for j in range(k)), g**z) == rows[z][k]
                tests += 1
        for k in range(2, g+1):
            choices = minorants([row[k] for row in rows])
            for width in (23, 24, 25):
                n = 2**width
                mean, joint, pair, debit = prices(width)
                value, a, b = max((a*mean-b*joint, a, b) for a, b in choices)
                for e in range(4, 17):
                    size = 2**e
                    net = value-debit-Fr(n*(n//size-1), 2)*pair
                    if net > Fr(".5"):
                        bits = k-1+width-d
                        together = k*(width-d+1)-1
                        passing.append((bits, together, width, g, k, size, float(net), a, b))
                        break
                if (width, g) == (24, 4):
                    print("width 24, g4, k, max after execution, coefficients", k, float(value-debit), a, b)
    print("partial prefix tests, passing plans", tests, len(passing))
    for column in (0, 1):
        minimum = min(row[column] for row in passing)
        print("best", column, [row for row in passing if row[column] == minimum])
    winners = {min(passing, key=lambda row: row[k]) for k in (0, 1)}
    for bits, together, width, g, k, size, *_ in sorted(winners):
        calendar(width, bits, 2)
        calendar(width, together, 1)
        # Visiting only the retained slots, charge all n for preparation.
        addr = width-(g.bit_length()-1)
        for worst in (False, True):
            visits = (k-1+k*addr if worst else k)*(2**width//g)
            f = (365-75)*86400-10801-2*546_864_323*Fr(".0066899224")
            remaining = f-Fr(2**width+together+visits, 1000)
            print("contributing visits, time", visits, int(remaining-12049-2*761_535_842*Fr(".001")),
                  int(remaining-2411))

    # Fixed groups. A symmetric law saturates the singleton minorant.
    for counts in product(range(9), repeat=3):
        first = next((c for c in counts if c % 2), 0)
        assert sum(c*(2-c) for c in counts) <= 3*int(first == 1)
    mean, joint, pair, debit = prices(24)
    width = 2**22
    singles = mean/4
    within = width*(width-1)*pair
    all_three = singles-within
    double = within/2
    assert all_three > 0 and 3*double+all_three <= 1 and all_three <= width**2*pair
    print("fixed three, gross and adjusted", float(all_three), float(all_three-debit))


def block_patterns(total, lower=()):
    """Blocks are sorted, and a common xor within each block is immaterial."""
    if not total:
        yield ()
        return
    from itertools import combinations_with_replacement
    for length in range(1, total+1):
        for block in combinations_with_replacement(range(4), length):
            if block < lower or block[0] != 0:
                continue
            canonical = min(tuple(sorted(x ^ j for x in block)) for j in range(4))
            if block == canonical:
                for rest in block_patterns(total-length, block):
                    yield (block,)+rest


def won(counts):
    return next((size for size in counts[:3] if size % 2), 0) == 1


def shifted_score(pattern, weights):
    total = 0
    for shifts in product(range(4), repeat=len(pattern)):
        counts = [0]*4
        for block, shift in zip(pattern, shifts):
            for x in block:
                counts[x ^ shift] += 1
        total += won(counts)
    score = Fr(total, 4**len(pattern))
    # On singleton blocks, use a separate occupancy recurrence.
    sizes = [block for block in pattern if len(block) > 1]
    singletons = len(pattern)-len(sizes)
    ways = 0
    for shifts in product(range(4), repeat=len(sizes)):
        occupied = Counter(x ^ shift for block, shift in zip(sizes, shifts) for x in block)
        for key, value in weights[singletons].items():
            ways += value*won([occupied[j]+key[j] for j in range(4)])
    assert score == Fr(ways, 4**len(pattern))
    return score


def collision_cost():
    weights = [Counter({(0, 0, 0, 0): 1})]
    for _ in range(6):
        table = Counter()
        for state, count in weights[-1].items():
            for j in range(4):
                child = list(state)
                child[j] += 1
                table[tuple(child)] += count
        weights.append(table)
    constraints = {(1, 0, Fr(0)), (0, 1, Fr(0))}
    stats = Counter()
    for z in range(1, 7):
        for pattern in block_patterns(z):
            same = sum(comb(c, 2) for block in pattern for c in Counter(block).values())
            diff = sum(comb(len(block), 2) for block in pattern)-same
            win = shifted_score(pattern, weights)
            delta = Fr(z*(32-5*z), 64)-win
            if delta > 0:
                constraints.add((same, diff, delta))
            stats["patterns"] += 1
            stats["assignments"] += 4**len(pattern)
    vertices = []
    for (s, d, a), (t, e, b) in combinations(constraints, 2):
        det = s*e-d*t
        if not det:
            continue
        x, y = (a*e-b*d)/det, (b*s-a*t)/det
        if all(i*x+j*y >= c for i, j, c in constraints):
            vertices.append((x, y))
    assert vertices
    print("collision patterns", dict(stats), "positive constraints", len(constraints)-2)
    mean, joint, pair, debit = prices(24)
    n = 2**24
    for size in (8, 16, 32, 64, 256):
        costs = [(x*(n//(4*size)-1)+y*(3*n//(4*size)), x, y) for x, y in vertices]
        charge, x, y = min(costs)
        net = (27*mean-5*joint)/64-debit-charge*n*pair/2
        print("period, costs and floor", 4*size, x, y, float(net))
        if size in (16, 64, 256):
            for cap in (2**30, 2**31):
                remaining = (365-75)*86400-10801-2*546_864_323*Fr(".0066899224")
                remaining -= Fr(n+68+3*n//4, 1000)+Fr(cap, 200)
                lower = net-Fr("3.22287")*n/cap
                print("raw cap, floor, remaining", cap, float(lower),
                      int(remaining-12049-2*761_535_842*Fr(".001")), int(remaining-2411))


def mask_orders():
    stats = Counter()
    for e in (2, 3, 4, 6, 8):
        size = 2**e
        period = 4*size
        for repeats in (2, 4, 8, 16):
            n = period*repeats
            for changes in (0, 1, 2):
                for j in range(3):
                    root = sum(1 << (4*y+(j ^ int(y < changes))) for y in range(size))
                    transformed = pascal(root, period)
                    base = (transformed & -transformed).bit_length()-1
                    assert base >= 1 and (base == 1) == (changes == 1)
                    for bit in range(-1, (repeats-1).bit_length()):
                        series = sum(root << (period*k) for k in range(repeats)
                                     if bit < 0 or (k >> bit) & 1)
                        weight = pascal(series, n)
                        order = (weight & -weight).bit_length()-1
                        assert order == base+n-period*(1+(2**bit if bit >= 0 else 0))
                        stats["high mask orders"] += 1
                    for bit in range(e):
                        low = sum(1 << (4*y+(j ^ int(y < changes)))
                                  for y in range(size) if y >> bit & 1)
                        series = sum(low << (period*k) for k in range(repeats))
                        weight = pascal(series, n)
                        assert (weight & -weight).bit_length()-1 >= n-period
                        stats["low mask orders"] += 1
    print("mask orders", dict(stats))


def split_word(word, size, side):
    return sum(((word >> (2*i+side)) & 1) << i for i in range(size//2))


def cell_tree(points, slot, origin, step, h, stats, grid_count):
    width = h.bit_length()
    suffix = 1 << width
    raw = reduce(xor, (1 << a for a, _, _ in points), 0)
    grid_count["occurrences"] += len(points)
    grid_count["odd"] += raw.bit_count()
    grid_count["occupied cells"] += 1
    grid_count["root odds"] += raw.bit_count() % 2
    for depth in range(width):
        size = suffix >> depth
        modulus = step << depth
        classes = defaultdict(list)
        for a, f, g in points:
            classes[a % (1 << depth)].append((a, f, g))
        rows, transformed = [], []
        for u, group in classes.items():
            base = origin+step*(u+slot*h)
            word, right, wrong, stripped = 0, 0, 0, 0
            for a, f, g in group:
                k = f//modulus
                l = -((base-g)//modulus)
                assert k+l == a >> depth
                word ^= 1 << (k+l)
                right ^= (k ^ l) & 1
                wrong ^= (k ^ ((base % modulus-g)//modulus)) & 1
                stripped ^= ((f+g-origin-step*u)//modulus) & 1
            zero, one = (split_word(word, size, j) for j in range(2))
            assert one.bit_count() % 2 == right
            assert (word.bit_count() ^ zero.bit_count()) & 1 == right
            assert wrong == right ^ ((base//modulus & 1)*(word.bit_count() & 1))
            stats["wrong lift"] += wrong != right
            stats["slot omitted"] += stripped != right
            grid_count["paired odd"] += (zero.bit_count() & one.bit_count()) & 1
            grid_count["unequal parities"] += word.bit_count() % 2
            grid_count["unequal words"] += zero != one
            profile = pascal(word, size)
            even, odd = (split_word(profile, size, j) for j in range(2))
            assert pascal(zero, size//2) == even ^ odd
            assert pascal(one, size//2) == odd
            assert (profile >> 1) & 1 == right
            rows.append(word)
            transformed.append(profile)
            stats["nodes"] += 1
        rank = binary_rank(rows)
        assert rank == binary_rank(transformed)
        stats["ranks"] += 1
        grid_count["peak rank"] = max(grid_count["peak rank"], rank)


def children():
    from prime_norm_half_lottery_period import positive_count
    stats = Counter()
    grids = defaultdict(Counter)
    for size, n in product((128, 256, 512, 1024, 2048), (4, 8)):
        u = size//(8*n)+1
        stride = 4*size*u
        base = 49*size**2//64
        for origin in range(base+1, base+21):
            if (96*origin+31) % 5 != 2:
                continue
            left, right = unaries(origin+n*stride-1)
            for factor in (1, 5):
                h, rem = divmod(u, factor)
                if rem or h <= 1:
                    continue
                step = 4*size*factor
                points = []
                direct = Counter()
                for f, v, branch, g, t in mixed_points(left, right, origin, step):
                    i, a = divmod((f+g-origin)//step, h)
                    if 0 <= i < n:
                        points.append((i, a, branch, f, v, g, t))
                        direct[i, a] += 1
                for a in range(h):
                    e = origin+step*a
                    # One exact start, lookup in the opposite direction by first degree.
                    lookup = {f % stride: f for f, _, _ in left}
                    assert len(lookup) == len(left)
                    tally = Counter()
                    for g, _ in right:
                        f = lookup.get((e-g) % stride)
                        if f is not None:
                            tally[(f+g-e)//stride] += 1
                    for i in range(n):
                        assert tally[i] == direct[i, a]
                        if size == 128:
                            assert tally[i] == positive_count(e+i*stride)
                            stats["positive counts"] += 1
                        stats["exact slots"] += 1
                for grid in (2, 4, 8, 16, 64*n):
                    cells = defaultdict(list)
                    for i, a, branch, f, v, g, t in points:
                        key = i, 2*a//h, branch, grid*v//size, grid*t//size
                        cells[key].append((a, f, g))
                    count = grids[grid if grid <= 16 else "full"]
                    for key, entries in cells.items():
                        cell_tree(entries, key[0], origin, step, h, stats, count)
                stats["panels"] += 1
    print("children", dict(stats))
    for grid, counts in grids.items():
        print("grid", grid, dict(counts))
    assert stats["wrong lift"] and stats["slot omitted"] and grids[2]["paired odd"]
    assert grids[2]["odd"] < grids[2]["occurrences"]


def code_ranks():
    with patch.dict(MODULI, {25: 0x9}):
        field = Field(25)
    orders = range(1, 20, 2)
    orbits = {j*2**i % field.order for i in range(25) for j in orders}
    assert len(orbits) == 250
    assert {j for j in range(1, 13) if 1+2**j in orbits} == {1, 2, 3, 4}
    rows = []
    for degree in range(5):
        for positions in combinations(range(25), degree):
            address = sum(2**j for j in positions)
            square = field.mul(address, address)
            word, power = 1, address
            for j in orders:
                word |= power << (1+25*(j//2))
                power = field.mul(square, power)
            rows.append((address, word))
    assert len(rows) == 15_276
    for depth in range(9):
        subset = [word for addr, word in rows if not (addr % 2**depth)]
        assert binary_rank(subset) == 251-depth
        assert binary_rank([word & (2**26-1) for word in subset]) == 26-depth
    # Directly find a kernel word whose first child has a nonzero next bit.
    basis = {}
    for index, (addr, word) in enumerate(rows):
        history = 1 << index
        while word and word.bit_length() in basis:
            row, selection = basis[word.bit_length()]
            word ^= row
            history ^= selection
        if word:
            basis[word.bit_length()] = (word, history)
            continue
        chosen = [a for j, (a, _) in enumerate(rows[:index+1]) if history >> j & 1]
        if sum(a % 4 == 3 for a in chosen) % 2:
            break
    else:
        raise AssertionError("missing child witness")
    assert not any(encode(field, chosen, 10))
    assert len(chosen) <= 252
    print("restricted ranks, witness size, last address", list(range(251, 242, -1)),
          len(chosen), chosen[-1])
    for depth in (1, 2, 8):
        m = 2**depth
        print("depth, extra parity, extra first, extra full", depth, m-1-depth,
              m*(26-depth)-26, m*(251-depth)-251)


def orientation():
    from flint import fmpz
    from prime_norm_half_lottery_period import positive_count
    from prime_norm_prefix_rank import crt

    primes = (5, 11)
    moduli = [p*p for p in primes]
    def entry(u, s, child):
        return u+256*(2*s+child)

    def occupied(u, s):
        return positive_count(entry(u, s, 0)) % 2 != positive_count(entry(u, s, 1)) % 2

    # For each row solve for the column giving both forced zeros, and vice versa.
    targets = [((p-31)*pow(96, -1, q)-256*c) % q
               for c, (p, q) in enumerate(zip(primes, moduli))]
    match = crt(targets, moduli)
    cols = [(match-u)*pow(512, -1, 3025) % 3025 for u in range(256)]
    weak = 0
    for u in range(256):
        s = (targets[0]-u)*pow(512, -1, 25) % 25
        assert (31+96*entry(u, s, 0)) % 25 == 5
        if occupied(u, s):
            weak += 1
            break
    assert weak
    for end in (256, 4096):
        for u, other_s in enumerate(cols):
            if other_s >= end:
                continue
            for s in range(end):
                other_u = (match-512*s) % 3025
                if other_u >= 256 or u == other_u:
                    continue
                if not any(fmpz(31+96*entry(u, s, c)).is_prime() for c in (0, 1)):
                    continue
                if not (occupied(u, s) and occupied(other_u, other_s)):
                    continue
                for a, t in ((u, other_s), (other_u, s)):
                    for c, p in enumerate(primes):
                        index = entry(a, t, c)
                        assert (31+96*index) % (p*p) == p
                        assert positive_count(index) == 0
                print("paired minor rows, columns, search range, one-prime error",
                      (u, other_u), (s, other_s), end, weak)
                return
    raise AssertionError("no paired orientation")


def state_bounds():
    # exp(4,800,000 / 2^25), with a geometric majorant for the terms above degree one.
    t = Fr(4_800_000, 2**25)
    assert 31*(1+t+t*t/(2*(1-t/3))) < 36
    for length in (2_000_000, 48_575_119, 50_000_000):
        cut = length//2-100
        assert (1+cut)**2 < 2**50
        pair = 2*(36/(cut*LO))**2+Fr(1, 2**150)
        delta = pair*2**25
        rounded = isqrt((delta.numerator*10**20)//delta.denominator)+1
        root = Fr(rounded, 10**10)
        assert root*root >= delta and root < Fr(".5")
        proportion = (Fr(".5")-root-Fr(1, 2**100))/(1-root)
        if length == 50_000_000:
            assert delta < Fr(".000290") and proportion > Fr(".4913")
        print("suffix bits, pair, n times pair, ceiling root, state fraction",
              length, float(pair), float(delta), float(root), float(proportion))
    cases = 0
    for m in range(1, 5):
        for rows in product(range(16), repeat=m):
            mass = sum(row.bit_count() for row in rows)
            largest = max(((a & b).bit_count() for a, b in combinations(rows, 2)), default=0)
            assert max(mass-4, 0)**2 <= (m-1)**2*4*largest
            cases += 1
    print("state comparisons", cases)
    for depth, count in ((6_790_000, 62_000), (58_000_000, 536_000)):
        spare = min(depth, 117_522_205-depth-4)-108*count
        assert spare >= 90_000
        assert 117_522_205-depth-4 > 50_000_000
        assert 2*count <= 1_500_000
        assert Fr(1, 2**23)-Fr(1, 2**38)-Fr("8.64e-12") > Fr(1, 2**24)
        assert 24+63+2 < 90
        print("low bits, paired markers, signature slack, rank exponent", depth, count, spare, count-90)


def reduced_prices():
    n = 2**24
    mean, joint, pair, debit = prices(24)
    for e in range(4, 17):
        size = 2**e
        u = Fr(n*(n//(4*size)-1), 2)*pair
        v = Fr(n*(3*n//(4*size)), 2)*pair
        ratio = (joint-2*u-6*v)/(mean-2*u-2*v)
        assert 2 < ratio < 3
        net = (27*mean-5*joint)/64-debit-Fr(11, 16)*u-v/8
        if size in (64, 256):
            cap = 2**29
            budget = (365-75)*86400-10801-2*546_864_323*Fr(".0066899224")
            budget -= Fr(n+68+3*n//4, 1000)+Fr(cap, 200)
            print("annulus, R, adjusted floor, residual seconds", size, float(net-Fr(n, cap)),
                  int(budget-12049-2*761_535_842*Fr(".001")), int(budget-2411))
    table = [partial_scores(4, z) for z in range(1, 33)]
    for removed in (1, 2):
        scores = [Fr(0)]+[row[2]+(row[3]-row[2])/2**removed for row in table]
        lower, a, b = max((a*mean-b*joint, a, b) for a, b in minorants(scores))
        score = lower-debit-Fr(n*(n//1024-1), 2)*pair
        print("guessed bits, minorant, conditional floor", removed, a, b, float(score))
        if removed == 1:
            assert score > Fr(".5")
            calendar(24, 67, 1)


if __name__ == "__main__":
    random_groups()
    grouped_masks()
    truncated()
    collision_cost()
    mask_orders()
    children()
    code_ranks()
    orientation()
    state_bounds()
    reduced_prices()
