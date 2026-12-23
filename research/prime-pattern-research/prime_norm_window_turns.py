"""Clipped symmetric-square prefixes and a two-query position selector."""

from bisect import bisect_left
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, factorial, gcd, isqrt

from flint import arb, ctx

from prime_norm_half_lottery_tag import decode
from prime_norm_prefix import H, LOSS
from prime_norm_window_gap import D_EXP, G_EXP
from prime_norm_window_ternary_pair import binary_rank, symmetric
from primitive import multiply
from quadratic_line_radius_strip_cubic_proof import constant
from quadratic_line_radius_strip_ternary_line import SQUARE, log_interval, positive, trial
from quadratic_line_radius_strip_third import clear_gap, difference_replay, sum_trace
from theta_decode import Field


ANCHOR_BITS = 172_000_000
SLOPE_BITS = ANCHOR_BITS-66
WIDTHS = (2**22-1, 2**21-1, 2**21-1)


def axis(limit, residue):
    """Sorted odd squares, one signed representative, distinguished by mod 16."""
    for root in range(1, isqrt(limit-1)+1, 2):
        square = root*root
        if root % 3 and square % 16 == residue:
            yield square


def unary_tables(low, anchor, step, field):
    """Draw-independent weights. Each pair of exponents adds to the row index."""
    first, second = [], []
    for square in axis(4*low, 1):
        exponent = (square-2*anchor)//(2*step)
        first.append((square, field.power(2, exponent)))
    for square in axis(4*low, 9):
        exponent = -(-square//(2*step))
        second.append((square, field.power(2, exponent)))
    return first, second


def partner_prefixes(second, period):
    """The two arrays at each residue give a range XOR in two lookups."""
    buckets = defaultdict(lambda: ([], [0]))
    for square, tag in second:
        values, prefix = buckets[square % period]
        values.append(square)
        prefix.append(prefix[-1] ^ tag)
    return buckets


def read_response(first, buckets, low, label, period, field, stats):
    """Sum inside the common annulus. Never form a list of matching pairs."""
    parity = tag = 0
    for square, weight in first:
        stats["lookups"] += 1
        match = buckets.get((2*label-square) % period)
        if not match:
            continue
        values, prefix = match
        left = bisect_left(values, 2*low-square)
        right = bisect_left(values, 4*low-square, left)
        stats["lower rejects"] += left
        stats["upper rejects"] += len(values)-right
        stats["multiple"] += right-left > 1
        stats["sites"] += right-left
        parity ^= (right-left) % 2
        tag ^= field.mul(weight, prefix[right] ^ prefix[left])
    return parity, tag


def proof(n, depth):
    d = 3**depth
    assert n % 7 == 2 and n % 8 == 5 and n % d == 1 and n < d**3
    k = (n-1)//(4*d)
    primary = sum_trace(depth, k, n)
    replay = difference_replay(n)
    assert primary == replay
    c, r = divmod(k+d//2, d)
    t = r-d//2
    passed = clear_gap(t, c)
    delta = t*t-c
    assert passed == (not c or delta < 0 or isqrt(delta)**2 != delta)
    return primary == n-1 and passed


def select(rows, read_flag, read_tag):
    """Request only the flags on the path and the one selected code."""
    if read_flag(0):
        choice = 0
    elif read_flag(1):
        choice = 1
    else:
        choice = 2
    field, start, first, spacing = rows[choice]
    position = decode(field, start, read_tag(choice), field.order)
    return None if position is None else first+spacing*position


def end_to_end(samples, depth):
    """Withhold unrequested answers. Check the final proof at each decoded slot."""
    stats = Counter()
    for index in range(len(samples[2])):
        panel = (samples[3][index % len(samples[3])], samples[2][index], samples[2][-1-index])
        flags = []
        codes = []

        def read_flag(i):
            flags.append(i)
            return panel[i][1]

        def read_tag(i):
            codes.append(i)
            return panel[i][2]

        rows = [entry[0] for entry in panel]
        candidate = select(rows, read_flag, read_tag)
        choice = next((i for i in range(2) if panel[i][3].bit_count() % 2), 2)
        assert flags == list(range(min(choice+1, 2))) and codes == [choice]
        stats["chosen "+str(choice)] += 1
        mask = panel[choice][3]
        if mask.bit_count() == 1:
            _, _, first, spacing = rows[choice]
            assert candidate == first+(mask.bit_length()-1)*spacing
        if candidate is None:
            stats["no code"] += 1
            continue
        verified = proof(candidate, depth)
        assert verified == trial(candidate)
        stats["verified" if verified else "rejected"] += 1
    assert all(stats[k] for k in ("chosen 0", "chosen 1", "chosen 2", "verified", "rejected"))
    print("three-row paths", dict(stats))


def row_tests():
    stats = Counter()
    depth = 6
    d = 3**depth
    step = 56*d
    anchor = constant(d, 7)
    low = 600*step
    fields = {degree: Field(degree) for degree in (2, 3)}
    samples = defaultdict(list)
    for degree, field in fields.items():
        first, second = unary_tables(low, anchor, step, field)
        width = field.order
        stats["fixed inputs"] += len(first)+len(second)
        for gap in range(1, 600, width):
            if width*gap < 600 or (width-1)*gap+12 > 600:
                continue
            period = 2*step*gap
            buckets = partner_prefixes(second, period)
            stats["spacings"] += 1
            for a in range(12):
                label = low+anchor+a*step
                origin = (label-anchor)//step
                parity, tag = read_response(first, buckets, low, label, period, field, stats)
                expected = wrong = marked = 0
                for j in range(width):
                    n = label+step*gap*j
                    assert low < n < 2*low
                    is_prime = trial(n)
                    assert proof(n, depth) == is_prime
                    count = positive(n, 4)
                    assert symmetric(n) == count % 2
                    assert not is_prime or count % 2
                    stats["prime"] += is_prime
                    stats["composite mark"] += bool(count % 2 and not is_prime)
                    stats["slots"] += 1
                    if count % 2:
                        expected ^= field.power(2, origin+j)
                        marked |= 1 << j
                    # Deliberately replace the ceiling on the second input by floor.
                    wrong ^= field.power(2, origin+j-1) if count % 2 else 0
                assert parity == marked.bit_count() % 2 and tag == expected
                stats["wrong carry"] += wrong != expected
                start = field.power(2, origin)
                samples[degree].append(((field, start, label, step*gap), parity, tag, marked))
                position = decode(field, start, tag, width)
                if not marked:
                    assert position is None
                if marked.bit_count() == 1:
                    assert position == marked.bit_length()-1
                    stats["first"] += position == 0
                    stats["last"] += position == width-1
                stats["rows"] += 1
                stats["weight "+str(marked.bit_count())] += 1
    assert all(stats[k] for k in ("lower rejects", "upper rejects", "wrong carry",
                                  "first", "last", "weight 0", "weight 2", "weight 3",
                                  "composite mark"))
    print("real rows", dict(stats))
    end_to_end(samples, depth)


def small_periods():
    stats = Counter()
    field = Field(3)
    for low, anchor, step in ((420, 13, 24), (2200, 37, 72), (8900, 205, 168)):
        first, second = unary_tables(low, anchor, step, field)
        for gap in (1, 8, 15):
            period = 2*step*gap
            buckets = partner_prefixes(second, period)
            for label in range(anchor, anchor+period//2, step):
                actual = read_response(first, buckets, low, label, period, field, stats)
                parity = tag = 0
                for x, weight in first:
                    for y, partner in second:
                        if 2*low <= x+y < 4*low and (x+y-2*label) % period == 0:
                            exponent, rem = divmod(x+y-2*anchor, 2*step)
                            assert not rem and field.power(2, exponent) == field.mul(weight, partner)
                            parity ^= 1
                            tag ^= field.power(2, exponent)
                assert actual == (parity, tag)
                stats["responses"] += 1
    assert stats["multiple"]
    print("short periods", dict(stats))


def policy_tests():
    stats = Counter()
    tables = []
    for bits in (3, 2, 2):
        field = Field(bits)
        entries = []
        for mask in range(1 << field.order):
            tag = 0
            for j in range(field.order):
                if mask >> j & 1:
                    tag ^= field.power(2, j)
            position = decode(field, 1, tag, field.order)
            count = mask.bit_count()
            hits = int(position is not None and (mask >> position) & 1)
            if count == 1:
                assert hits
            entries.append((count, hits))
        tables.append(entries)
    for rows in product(*tables):
        first, second, third = rows
        chosen = first if first[0] % 2 else second if second[0] % 2 else third
        stats["paths"] += 1
        stats["success"] += chosen[1]
        stats["last without flag"] += not (first[0] % 2 or second[0] % 2)
        stats["odd miss"] += chosen[0] % 2 and not chosen[1]
    assert stats["odd miss"]
    for count in range(25):
        for numerator in range(76):
            future = F(numerator, 100)
            minimum = int(count == 1)+(1-count % 2)*future
            assert minimum >= future+(1-future)*count*(2-count)
            stats["inequalities"] += 1
    assert F(76, 100)+(1-F(76, 100))*3*(-1) > 0
    print("policy", dict(stats))


def coarse_clip(first, second, n, low):
    """A fixed row bin and a single interval for its partner, in scaled integers."""
    unit = 16*n*low
    width = 4*low*(4*n-1)
    index = 8*n*n*first//width
    position = 8*n*n*second+index*width
    return index < 2*n and n*unit-width < position <= (2*n-1)*unit+2*low


def boundary_tests():
    stats = Counter()
    for n in (3, 7, 15, 31):
        unit = 32*n
        width = unit-8
        for t in range(4*n):
            for error in range(5):
                total = t*unit+error
                for i in range(2*n+1):
                    for offset in (0, 1, width-1):
                        x = i*width+offset
                        if x > total:
                            continue
                        y = total-x
                        # Set 2Y=n·unit, so the scaled coordinates are x/unit,y/unit.
                        keep = coarse_clip(x, y, n, n*unit//2)
                        assert keep == (n <= t < 2*n)
                        stats["edges"] += 1
                        stats["last bin needed"] += keep and i == 2*n-1
                        ordinary = x//unit
                        plain = n*unit-unit < y+ordinary*unit <= (2*n-1)*unit+4
                        stats["ordinary failures"] += keep != plain
    assert stats["ordinary failures"] and stats["last bin needed"]
    print("clip boundaries", dict(stats))


def bin_reader_tests():
    stats = Counter()
    # The origins are offset by a full start interval, including on low aliases.
    for n, step, anchor in ((3, 24, 13), (7, 24, 13), (15, 72, 37)):
        size = 4
        low = step*64*n*n*size
        origin = low+step*size+anchor
        spacing = low//n
        first = list(axis(4*low, 1))
        second = list(axis(4*low, 9))
        field = Field(n.bit_length())
        for a in range(size):
            start = origin+a*step
            by_value = defaultdict(list)
            for y in second:
                by_value[y % (2*spacing)].append(y)
            tag = parity = 0
            for x in first:
                for y in by_value[(2*start-x) % (2*spacing)]:
                    keep = coarse_clip(x, y, n, low)
                    j = (x+y-2*start)//(2*spacing)
                    assert keep == (0 <= j < n) == (2*low <= x+y < 4*low)
                    stats["sites"] += 1
                    stats["below"] += j < 0
                    stats["above"] += j >= n
                    if keep:
                        parity ^= 1
                        tag ^= field.power(2, j)
            direct = [positive(start+j*spacing, 4) % 2 for j in range(n)]
            expected = 0
            for j, marked in enumerate(direct):
                if marked:
                    expected ^= field.power(2, j)
            assert parity == sum(direct) % 2 and expected == tag
            stats["rows"] += 1
    assert stats["above"] and stats["below"]
    print("bin reader", dict(stats))


def rank_tests():
    stats = Counter()
    for n, step, anchor in ((3, 24, 13), (7, 72, 37), (15, 168, 205)):
        size = 2**48
        low = 2**75*step
        origin = low+step*size+anchor
        period = 2*step
        residues = next((i, j) for i in range(1, period, 6) for j in range(1, period, 6)
                        if i*i % 16 == 1 and j*j % 16 == 9
                        and (i*i+j*j-2*anchor) % period == 0)
        for spacing in (ceil(F(low, n*step))*step, (low//step+size//2)//n*step):
            beta = origin+step*size//2-n*spacing
            def fixed_squares(residue):
                for i in range(2*n):
                    root = isqrt(2*i*spacing+beta)
                    root -= (root-residue) % period
                    assert 0 < root*root < 4*low
                    yield root*root

            first, second = [list(fixed_squares(r)) for r in residues]
            matrix = []
            for i, x in enumerate(first):
                row = 0
                for j, y in enumerate(second):
                    shift = i+j-n
                    a, rem = divmod(x+y-2*(origin+shift*spacing), period)
                    assert not rem and 0 <= a < size
                    keep = coarse_clip(x, y, n, low)
                    assert keep == (0 <= shift < n)
                    row |= keep << j
                    stats["reachable"] += 1
                matrix.append(row)
            assert binary_rank(matrix) == 2*n
            stats["full rank"] += 1
    print("rank of partial clip", dict(stats))


def vandermonde(indices):
    determinant = 1
    for i, j in combinations(indices, 2):
        determinant = multiply(determinant, (1 << i) ^ (1 << j))
    return determinant


def powers_in(word):
    return [i for i in range(word.bit_length()) if word >> i & 1]


def cofactor_tests():
    stats = Counter()
    for size in (2, 3, 4, 5):
        for indices in combinations(range(9), size):
            det = vandermonde(indices)
            assert det and det.bit_length() <= 9*size**2
            for j in range(size):
                combined = 0
                for h in indices:
                    others = [k for k in indices if k != h]
                    combined ^= vandermonde(others) << (sum(others)+h*j)
                assert combined == (0 if j else det)
                stats["columns"] += 1

    # Three slopes, each queried at several translated anchors.
    p, split = 47, 2**12
    indices = (0, 1, 3)
    shifts = powers_in(vandermonde(indices))
    chosen_degree = shifts[0]
    translations = []
    for h in indices:
        others = [k for k in indices if k != h]
        for k in powers_in(vandermonde(others) << sum(others)):
            translations.append((1+h*p, k))
    witnesses = []
    for lift in range(p):
        r = p*lift
        first = -((13*pow(24, -1, p*p)+r+p*chosen_degree)*pow(split, -1, p*p)) % (p*p)
        for x in range(first, split, p*p):
            label = 13+24*(r+split*x+p*chosen_degree)
            assert label % (p*p) == 0
            if trial(label//(p*p)):
                witnesses.append((r, x))

    def clean(r, x):
        a = r+split*x
        return all(gcd(13+24*(a+k*p), gap) == 1 for gap, k in translations)

    selected = []
    for r, x in witnesses:
        if any((sign*(r-other)+p*(k-chosen_degree)) % (p*p) == 0
               for other, _ in selected for k in shifts for sign in (-1, 1)):
            continue
        if clean(r, x) and all(clean(other, x) and clean(r, y) for other, y in selected):
            selected.append((r, x))
    assert len(selected) >= 2
    for r, x in selected:
        for _, y in selected:
            a = r+split*y
            assert clean(r, y)
            direct = sum(positive(13+24*(a+p*k), 4) for k in shifts) % 2
            assert direct == (x == y)
            actual = 0
            for gap, k in translations:
                for j in range(3):
                    actual ^= positive(13+24*(a+p*k+j*gap), 4) % 2
                    stats["signed counts"] += 1
                stats["clean translates"] += 1
            assert actual == direct
    print("cofactor", dict(stats), "witnesses, clean rank", len(witnesses), len(selected))


def physical():
    low2, high2 = log_interval(3)
    low3, high3 = log_interval(2)
    assert 3*D_EXP*low3 > H*high2
    assert G_EXP*low3+3*low2 > (H-30)*high2
    assert G_EXP*high3+4*high2 < H*low2
    assert 99_999_999*(3*high2+log_interval(9)[1]) < (H-30)*low2
    assert 110_730_948 < D_EXP*low3/high2 < D_EXP*high3/low2 < 110_730_949
    assert 3+110_730_949+49_000_000+ANCHOR_BITS < H-30-450_000
    assert ANCHOR_BITS > H//2+8
    assert 6*8*max(WIDTHS)**2 < 2**50
    assert H//2+31-SLOPE_BITS < -5_000_000
    first, second, _ = WIDTHS
    assert first == 3*23*89*683 and second == 7*7*127*337
    assert first*second < 2**43 and gcd(first, second) == 1
    for degree in (21, 22):
        field = Field(degree)
        assert field.generator() == 2
        assert field.power(2, field.order) == 1
        assert decode(field, 1, field.power(2, field.order-1), field.order) == field.order-1
    epsilon = F(1, 2**180)
    lower = 1/(F(".03247138845")*H*high2)-epsilon
    upper = 1/(F(".03225094861")*(H-34)*low2)+epsilon
    pair = upper**2+epsilon
    extra = 1/(F(".03225094861")*(H-290)*low2*2**25)+F(1, 2**126)
    floor = 0
    for width in reversed(WIDTHS):
        opportunity = width*lower-width*(width-1)*pair
        assert 0 < opportunity < 1 and floor <= F(3, 4)
        floor += (1-floor)*opportunity
    net = floor-sum(WIDTHS)*extra-LOSS
    assert net > F(".5137")
    assert (2**27)*lower > 1
    print("row opportunities, gross, false debit, net",
          *[float(n*lower-n*(n-1)*pair) for n in WIDTHS],
          float(floor), float(sum(WIDTHS)*extra), float(net))
    b = H-110_730_948-2
    primary = 2*b+3*(D_EXP-1)
    replay = 2*H
    bits = 3*(ANCHOR_BITS+SLOPE_BITS)
    remaining = 290*86400-10800-120-(primary+replay)*SQUARE-F(sum(WIDTHS), 1000)
    print("packed bytes, primary and replay equivalents, remaining seconds",
          (bits+7)//8, primary, replay, int(remaining))


def slope_bounds():
    ctx.prec = 160
    mean = (arb(5_000_000)/128).log()/2
    assert arb("5.28645") < mean < arb("5.28647")
    error = 10*arb(128)*arb(2).log()/2**64
    assert error < arb("1e-15")
    assert (-arb("5.28644")).exp()+arb("5.287")**25/factorial(25) < arb(".005061")
    assert 24*5_000_000-SLOPE_BITS < -50_000_000
    assert ANCHOR_BITS-H//2-30-5_000_000 > 900_000
    assert 1001**4 < 2**40 and 1+1_000_000*arb(2).log() < 2**20
    assert 1_001_000-SLOPE_BITS < -1000
    assert 22+20-120 == -78
    assert 23+2001+1_000_000-SLOPE_BITS < -1000
    assert 43+2001+1_000_000+164 == 1_002_208
    assert H//2+31+1_000_022+2001-ANCHOR_BITS < -4_900_000
    assert ANCHOR_BITS//2-1-1_000_022-2*2001 > 84_995_000
    assert 300+165+1-2000 == -1534
    assert 29+22+164+302-999 == -482
    assert 1+22+164+100 < 300
    print("inert slope reciprocal sum main", float(mean))


if __name__ == "__main__":
    physical()
    slope_bounds()
    row_tests()
    small_periods()
    policy_tests()
    boundary_tests()
    bin_reader_tests()
    rank_tests()
    cofactor_tests()
