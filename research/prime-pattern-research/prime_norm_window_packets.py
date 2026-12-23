"""Low vertical words, paired affine lifts and dyadic residue controls."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd

from prime_norm_half_jump import first, second, rank
from prime_norm_prefix import H as E
from prime_norm_window_blocks import chart, point_at
from prime_norm_window_crt import centered, horizontal, vertical
from prime_norm_window_permutations import sites, vertical_root


def binary_lifts(side, block, origin, stats):
    width = side//block
    scale, rem = divmod(block, width)
    assert scale and not rem
    partner_constant = -pow(3, -1, 2*side)
    seen = set()
    for low in range(block):
        t0 = vertical_root(origin-horizontal(2*low), block)
        base = (horizontal(2*low)+vertical(t0)-origin)//block
        a, d = 12*low+1, 16*t0+3
        slope = centered(-a*pow(d, -1, width), width)
        offset = centered(-base*pow(d, -1, width), width)
        sigma = -(a+6*block)*pow(d, -1, 4*block) % (4*block)
        assert sigma % 4 == 1 and sigma not in seen
        seen.add(sigma)
        carries = []
        for x in range(-width//2, width//2):
            u = low+block*x
            i = 2*u
            other = centered(partner_constant-i, 2*side)
            branch = (3*(i+other)+1)//(2*side)
            z = centered(slope*x+offset, width)
            t = t0+block*z
            # t0 is centered, so the exact half-open interval can need a lift.
            raw = t
            t = centered(t, side)
            z = (t-t0)//block
            carry = (slope*x+offset-z)//width
            carries.append(carry)
            linear = (base+d*offset)//width+(a+d*slope)//width*x-d*carry
            height = linear+scale*(6*x*x+8*z*z)
            assert height*side == horizontal(i)+vertical(t)-origin
            assert (height-linear-6*scale*x) % (4*scale) == 0
            stats["prefix failures"] += (height-linear-6*scale*x) % (8*scale) != 0
            stats["center carry"] += t != raw
            stats["nonzero carry"] += carry != 0
            stats["lost remainder"] += height != linear
            stats["roots"] += 1
            for index, shift in ((i, 0), (other, branch*(other-i))):
                y = height+shift
                assert y*side == horizontal(index)+vertical(t)-origin
                shift0 = 0 if i == index else branch*(i+other-4*low)
                assert ((a+6*block)*x+d*z+base-width*(y-shift0)) % (4*block) == 0
                yield index, t, y, carry*d, scale*(6*x*x+8*z*z)
        if width >= 8:
            assert any(p == q == r for p, q, r in zip(carries, carries[1:], carries[2:]))
            stats["triple"] += 1
    assert len(seen) == block


def lift_controls():
    stats = Counter()
    for power in (6, 7, 8, 9, 10):
        side = 2**power
        wheel = 15 if side < 512 else 105
        u = wheel//3
        size = 1 << (power+1-wheel.bit_length())
        step = side*u
        for offset in (0, 1, u, 21, step//2+21, step-1):
            origin = step*size+offset
            direct = {x: sites(origin+step*x) for x in range(size)}
            for cut in sorted({(power+1)//2, power-3, power-1}):
                block = 2**cut
                found = defaultdict(set)
                wrong_carry = set()
                wrong_rest = set()
                by_t = defaultdict(list)
                for i, t, y, omitted, rest in binary_lifts(side, block, origin, stats):
                    if y % u == 0:
                        by_t[t].append((i, y))
                        if 0 <= y < u*size:
                            found[y//u].add((i, t))
                    for wrong, output in ((y+omitted, wrong_carry), (y-rest, wrong_rest)):
                        if 0 <= wrong < u*size and wrong % u == 0:
                            output.add((i, t, wrong//u))
                if power == 9 and offset % 35 == 21:
                    assert all(len(row) == 1 for row in by_t.values())
                    stats["guarded panels"] += 1
                stats["double wheel"] += sum(len(row) == 2 for row in by_t.values())
                assert all(found[x] == row for x, row in direct.items())
                truth = {(i, t, x) for x, row in direct.items() for i, t in row}
                stats["missed carry"] += len(truth-wrong_carry)
                stats["missed remainder"] += len(truth-wrong_rest)
                for a, b in ((0, 1), (size-1, 3), (size//2, size-1)):
                    window = size//2
                    expected = {(i, t, j) for j in range(window)
                                for i, t in direct[(a+b*j) % size]}
                    recovered = {(i, t, j) for i, t, x in truth
                                 if (j := (x-a)*pow(b, -1, size) % size) < window}
                    assert recovered == expected
                    stats["last"] += any(j == window-1 for i, t, j in recovered)
                    stats["odd branch"] += sum(i % 2 for i, t, j in recovered)
                    stats["even branch"] += sum(i % 2 == 0 for i, t, j in recovered)
                    stats["bad slope"] += expected != {
                        (i, t, j) for j in range(window)
                        for i, t in direct[(a+(b ^ 2)*j) % size]}
                    stats["windows"] += 1
    assert all(stats[k] for k in ("missed carry", "missed remainder", "last", "bad slope",
                                  "double wheel", "guarded panels", "center carry", "triple"))
    print("paired lifts", dict(stats))


def chart_moment(depth, side, wheel, stride, shared, proof):
    """Count all chart pairs twice, directly and using the residual line."""
    width = side//depth
    assert depth % (width*shared) == 0 and depth % stride == 0
    mod = side*wheel*shared
    start = -(side//2)
    low_t = {second(t) % depth: t for t in range(depth)}
    slopes = Counter()
    totals = Counter()
    raw = 0
    linear = 0
    for z0 in range(depth):
        t0 = low_t[(proof-first(z0)) % depth]
        a, b = 4*z0+1, 48*t0+9
        slope = -a*pow(b, -1, width*shared) % (width*shared)
        slopes[slope] += 1
        counts = Counter()
        for r, w in product(range(4*width), range(width)):
            z = z0+depth*r-2*side
            t = t0+depth*w+start
            label = (first(z)+second(t)) % mod
            counts[label] += 1
            totals[t % stride, label] += 1
        raw += sum(v*v for v in counts.values())
        for u in range(1-4*width, 4*width):
            v0 = (slope*u+width-1) % (width*shared)-width+1
            for v in range(v0, width, width*shared):
                zbase = z0-2*side
                tbase = t0+start
                const = (4*zbase+1)*u+(48*tbase+9)*v+depth*(2*u*u+24*v*v)
                for r in range(max(0, -u), min(4*width, 4*width-u)):
                    for w in range(max(0, -v), min(width, width-v)):
                        linear += (const+depth*(4*r*u+48*w*v)) % wheel == 0
    assert raw == linear
    total = sum(v*v for v in totals.values())
    assert total <= raw*(depth//stride)
    assert set(slopes) == set(range(3, width*shared, 4)) and len(set(slopes.values())) == 1
    return raw, total, totals


def moment_controls():
    stats = Counter()
    for depth, side, wheel in ((8, 32, 3), (16, 64, 5), (16, 128, 15), (32, 128, 35)):
        width = side//depth
        for proof, shared, stride in product((0, depth//2-1), (1, 2), (2, 4)):
            raw, total, totals = chart_moment(depth, side, wheel, stride, shared, proof)
            stats["panels"] += 1
            stats["chart pairs"] += raw
            stats["block pairs"] += total
            stats["maximal one-block hits"] += sum(
                max(totals[t, a] for t in range(stride)) for a in {key[1] for key in totals})
            assert raw >= depth*4*width**2
            stats["same chart off diagonal"] += raw-depth*4*width**2
            stats["mixed charts"] += total-raw
    assert stats["mixed charts"] and stats["same chart off diagonal"]
    print("second moment", dict(stats))


def factor_controls():
    stats = Counter()
    for side in (16, 32, 64, 128):
        blocked = defaultdict(list)
        for z, t in product(range(-2*side, 2*side), range(-side//2, side//2)):
            label = 32*(first(z)+second(t))+31
            if 32*side**2 <= label < 128*side**2 and label % 3 == 1:
                blocked[label].append((z, t))
        for label, points in blocked.items():
            for (z, t), (zz, tt) in combinations(points, 2):
                for stride in (2, 4, 8, 16):
                    if (tt-t) % stride:
                        continue
                    assert (zz-z) % stride == 0
                    u, v = (zz-z)//stride, (tt-t)//stride
                    g = gcd(u, v)
                    u, v = u//g, v//g
                    assert u % 2 == v % 2 == 1
                    rho = gcd(u, 3)
                    x, y = 4*z+1, 16*t+3
                    ell, rem = divmod((x+2*stride*g*u)*rho, 3*v)
                    assert not rem and ell % 2
                    assert -u*ell == rho*(y+8*stride*g*v)
                    left = u*u+12*v*v
                    right = 3*ell*ell+16*stride*stride*rho*rho*g*g
                    assert left*right == rho*rho*label
                    assert (3*v*ell//rho-2*stride*g*u, -u*ell//rho-8*stride*g*v) == (x, y)
                    stats["pairs"] += 1
                    stats["denominator three"] += rho == 3
                    stats["negative line"] += ell < 0
                    stats["unequal powers"] += (u % 4) != (v % 4)
    assert stats["denominator three"] and stats["negative line"]
    print("repeated label", dict(stats))


def conic_controls():
    stats = Counter()
    for bits in (7, 9, 11, 13):
        precision = 2**bits
        root_bits = (bits+1)//2
        lift = 2**root_bits
        table = {(x*x % (2*precision), x % 4): x for x in range(1, precision, 2)}
        for coefficient in (12, 64, 192):
            h = (coefficient & -coefficient).bit_length()-1
            for target in (1, 5, 7, 13, -3):
                for parity, sign in product(range(2), (1, 3)):
                    base = table.get(((target-coefficient*parity**2) % (2*precision), sign))
                    if base is None:
                        stats["empty"] += 1
                        continue
                    slopes = Counter()
                    for y in range(parity, lift, 2):
                        root = table[((target-coefficient*y*y) % (2*precision), sign)]
                        slope = -coefficient*y*pow(root, -1, precision) % precision
                        slopes[slope % (precision//lift)] += 1
                        for j in range(precision//lift):
                            value = (root+slope*lift*j) % precision
                            yy = y+lift*j
                            assert value == table[((target-coefficient*yy*yy) % (2*precision), sign)]
                            stats["lifts"] += 1
                            stats["constant error"] += value != root
                    for a in (1, 2, 4, 6, 8, 10):
                        hits = Counter()
                        for k, weight in slopes.items():
                            hits[a*k % (precision//lift)] += weight
                        bound = lift*2**h*gcd(a, precision)
                        assert max(hits.values())*(precision//lift) <= bound
                        stats["Fourier bounds"] += 1
    assert stats["constant error"] and stats["empty"]
    print("large factor", dict(stats))


def physical():
    k = E//2
    side = k-19
    d_max = 117_698_032
    s = 512
    assert (side, pow(2, side, 7), pow(2, 2*side, 5)) == (166_096_401, 1, 4)
    for branch, p, target in ((-2, 5, 2), (1, 7, 3)):
        x = 2*pow(2, side, p)*branch % p
        assert all((4*x*x+3*y*y-target) % p for y in range(p))
    assert 2*side-3*85_000_000 == 77_192_802
    assert 2*side-3*99_657_852 == 33_219_246
    omega = 82_025+Q(48_574_163, 20)
    assert omega < 2_510_734
    log_wheel = 48_574_163
    loss = Q("1.585")*omega+56
    area = 77_192_802-33-50
    short = 36_596_383-25
    area_error = loss+Q(3, 2)*log_wheel-area
    edge_error = loss+1+Q(1, 2)*log_wheel-short
    assert area_error < -351_900 and edge_error < -8_000_000
    print("wheel relative error log2", float(area_error), float(edge_error))
    assert 12+32_000_000+3*99_657_852-2*side == -1_219_234
    assert 2*99_657_852+2-side < 117_522_239
    # All chart differences, charging the diagonal once per complete slope.
    assert 128*16+1 < 2**12
    assert 16*(128*16+1) < 2**16 and 840 < 2**10
    assert 117_521_799-4 > 48_574_163+443+400
    assert 26+50+5-s == -431
    assert (26+67+50-s)//2 == -185
    assert 2*side+7 < 2**29
    assert Q(".694")*(2*side+12)+1 < 2**28
    assert Q(".694")*(side+5)+1 < 2**27
    assert 228*2**54 < 2**62
    assert 3*(2*s+5)*2**56 < 2**s
    assert 2*side+12-Q(5, 2)*d_max-3*s-90 > 37_000_000
    assert 840 < 2**10
    assert 25+1+29+34+12+6-s//2 == -149
    assert 25+1+29+11+12+6-s < -420
    assert Q(1, 2**149)+Q(1, 2**428)+Q(1, 2**431) < Q(1, 2**140)
    cut = 85_000_000
    prefix = 2*cut+2-side
    raw_exp = 42+2*(side-cut)+10-48_397_929+2-prefix
    assert raw_exp+25-111_000_000 < -1_108_000
    assert 2*side-3*cut-33-4-48_574_163 > 28_618_000
    assert 111_000_000-28_617_999+25 < cut-1_000_000
    assert 457+25-600 == -118
    print("log2 bounds cross slots, middle, large, adaptive", -431, -149, -428, -184.5)
    print("binary precision at cuts", *(2*cut+2-side for cut in (85_000_000, 99_657_852)))



def reduced_blocks():
    stats = Counter()
    for power, cut, wheel in ((6, 3, 15), (8, 4, 15), (9, 5, 105), (10, 5, 105)):
        side, block = 2**power, 2**cut
        size = 1 << (power+1-wheel.bit_length())
        prefix = 4*block**2//side
        assert size % prefix == 0
        for offset in (0, 1, 21, 3*side+21):
            origin = side*size*(wheel//3)+offset
            for low in range(prefix):
                expected = set()
                for x in range(low, size, prefix):
                    for i, t in sites(origin+side*(wheel//3)*x):
                        signed = (6*i+1)*(-1 if i % 2 else 1)
                        assert signed % 4 == 1
                        expected.add(((signed-1)//4, t, x))
                target = 3*origin+side*wheel*low
                found = set()
                matrix = [0]*block
                for z0 in range(block):
                    center, steps, widths = chart(z0, cut, target, 4*side)
                    stats["setups"] += 1
                    active = False
                    for a, b in product(*(range(-w, w+1) for w in widths)):
                        z, t = point_at(center, steps, a, b)
                        stats["visits"] += 1
                        energy = first(z)+second(t)
                        assert (energy-target) % (4*block**2) == 0
                        x, rem = divmod(energy-3*origin, side*wheel)
                        if rem or not 0 <= x < size:
                            continue
                        assert x % prefix == low
                        found.add((z, t, x))
                        matrix[t % block] ^= 1 << (x//prefix)
                        active = True
                    stats["empty"] += not active
                assert found == expected
                weight = sum(row.bit_count() for row in matrix)
                stats["sites"] += len(found)
                stats["canceled"] += len(found)-weight
                stats["rank"] += rank(matrix)
                stats["prefixes"] += 1
    assert stats["empty"] and stats["sites"]
    print("reduced blocks", dict(stats))


def shared_seed():
    stats = Counter()
    for bits in (2, 3, 4):
        n = 2**bits
        half = n//2
        for height in (2, 4, 8):
            size = n*height
            differences = defaultdict(Counter)
            wrong = defaultdict(Counter)
            for seed in range(half*height):
                slices = [(2**j*seed)//half for j in range(bits)]
                shifts = [sum(v for j, v in enumerate(slices) if i >> j & 1)
                          for i in range(n)]
                basic = [seed*i//half for i in range(n)]
                kernel = [(0, 0)]
                for j, v in enumerate(slices):
                    kernel += [(i+2**j, (x-2**j-n*v) % size) for i, x in kernel]
                assert sorted(kernel) == [(i, (-i-n*shifts[i]) % size) for i in range(n)]
                for i, j in combinations(range(n), 2):
                    differences[i, j][(shifts[j]-shifts[i]) % height] += 1
                    wrong[i, j][(basic[j]-basic[i]) % height] += 1
                for r in range(n):
                    corrected = []
                    for x in range(size):
                        j = (x-r) % n
                        delta = 2*seed*j-n*shifts[j]
                        corrected.append((x+delta) % size)
                    assert len(set(corrected)) == size
                    stats["permutations"] += 1
                    for a in range(height):
                        direct = [(r+i+n*(a+shifts[i])) % size for i in range(n)]
                        assert len(set(direct)) == n
                        for i, x in enumerate(direct):
                            assert (x-r) % n == i
                            assert ((x-r)//n-a-shifts[i]) % height == 0
                            assert corrected[x] == (r+n*a+(1+2*seed)*i) % size
                            stats["wrap errors"] += (x//n-a-shifts[i]) % height != 0
                            stats["addresses"] += 1
                        stats["draws"] += 1
            assert all(set(counts.values()) == {half} and len(counts) == height
                       for counts in differences.values())
            stats["pairs"] += len(differences)
            stats["wrong pairs"] += sum(counts != wrong[pair] for pair, counts in differences.items())
    assert stats["wrong pairs"] and stats["wrap errors"]
    print("overlap seed", dict(stats))



def adaptive():
    stats = Counter()
    for side in (128, 256, 512):
        wheel = 15
        size = 1 << (side.bit_length()-wheel.bit_length())
        width, stride = 2, 16
        for off in (0, 1, 6, 21):
            origin = side*size*(wheel//3)+off
            blocks = [{t % stride for i, t in sites(origin+side*(wheel//3)*x)} for x in range(size)]
            for disclosed in (1, 2, 4):
                mass = Counter((x % disclosed, t) for x, support in enumerate(blocks) for t in support)
                moment = sum(count*count for count in mass.values())
                for slope in (1, 3, size-1):
                    supports = [set.union(*(blocks[(a+slope*j) % size] for j in range(width)))
                                for a in range(size)]
                    active = sum(bool(row) for row in supports)
                    for messages in (1, 2, 4):
                        capacity = 2*messages
                        hits = 0
                        for residue in range(disclosed):
                            incidence = Counter(t for row in supports[residue::disclosed] for t in row)
                            chosen = {t for t, _ in incidence.most_common(capacity)}
                            hits += sum(bool(row & chosen) for row in supports[residue::disclosed])
                        assert hits*hits <= width**2*capacity*disclosed*moment
                        assert hits <= active
                        stats["selected hits"] += hits
                        stats["full information"] += active
                        stats["panels"] += 1
    assert stats["selected hits"] < stats["full information"]
    print("adaptive probes", dict(stats))



if __name__ == "__main__":
    lift_controls()
    moment_controls()
    factor_controls()
    conic_controls()
    physical()
    reduced_blocks()
    shared_seed()
    adaptive()
