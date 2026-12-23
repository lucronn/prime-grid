"""Small exact controls for the contracted section and segment bounds."""

from collections import Counter, defaultdict
from functools import cache
from fractions import Fraction
from math import comb, factorial, isqrt, log2
from random import Random

from prime_norm_window_strips import R, b, f
from prime_norm_window_zero import pascal, submasks, xor_sum


def set_bits(word):
    while word:
        bit = word & -word
        yield bit.bit_length()-1
        word ^= bit


def insert(pivots, word):
    while word:
        first = word.bit_length()-1
        if first not in pivots:
            pivots[first] = word
            return True
        word ^= pivots[first]
    return False


@cache
def interval(s, delta):
    """All sections j with j OR delta = s."""
    if delta & ~s:
        return 0
    return sum(1 << (s ^ d) for d in submasks(delta))


def upper(word):
    return xor_sum(interval(j, j) for j in set_bits(word))


def buckets(width, step, alpha, kappa):
    result = defaultdict(set)
    for w in range(width):
        h, low = divmod((kappa+alpha*w*w) % width, step)
        result[low].add(h)
    return result


@cache
def fibre(highs, count):
    free = forced = 0
    for u in range(count):
        hits = sum(h & u == u for h in highs)
        if hits == len(highs):
            forced |= 1 << u
        elif hits:
            free |= 1 << u
    return free, forced


def freedoms(groups, step, count):
    """Free upper moments and the masks supporting forced ones, by low section."""
    free = [0]*step
    forced = [0]*step
    for low, highs in groups.items():
        varying, constant = fibre(frozenset(highs), count)
        for j in submasks(low):
            free[j] |= varying
            forced[j] |= constant
    masks = []
    for j in range(step):
        mask = 0
        for u in set_bits(forced[j] & ~free[j]):
            mask |= u
        masks.append(mask)
    return free, masks


@cache
def row_minimum(row, free, mask):
    """Fold onto submasks of mask, then enumerate at most 16 possibilities."""
    moments = upper(row)
    allowed = list(submasks(mask))
    result = len(allowed)+1
    for bits in range(1 << len(allowed)):
        candidate = sum(1 << allowed[i] for i in set_bits(bits))
        if (upper(candidate) ^ moments) & ~free == 0:
            result = min(result, bits.bit_count())
    assert result <= len(allowed)
    return result


def minimum(word, step, free, masks):
    rows = [0]*step
    for index in set_bits(word):
        h, j = divmod(index, step)
        rows[j] |= 1 << h
    return sum(row_minimum(row, f1, mask) for row, f1, mask in zip(rows, free, masks))


def span_tests():
    stats = Counter()
    rng = Random(266)
    for width in (16, 32):
        for step in (8, 16):
            if step >= width:
                continue
            for alpha in range(1, width, 2):
                for kappa in range(width):
                    groups = buckets(width, step, alpha, kappa)
                    free, masks = freedoms(groups, step, width//step)
                    pivots = {}
                    word = 0
                    for low, highs in groups.items():
                        lifts = [low+step*h for h in sorted(highs)]
                        for delta in range(width):
                            start = interval(lifts[0], delta)
                            if rng.getrandbits(1):
                                word ^= start
                            for other in lifts[1:]:
                                diff = start ^ interval(other, delta)
                                insert(pivots, diff)
                                stats["changes"] += 1
                    assert len(pivots) == sum(x.bit_count() for x in free)
                    for j in range(step):
                        for u in set_bits(free[j]):
                            witness = sum(1 << (j+step*h) for h in submasks(u))
                            assert not insert(pivots, witness)
                            stats["independent"] += 1
                    if len(pivots) <= 9:
                        words = [word]
                        for vector in pivots.values():
                            words.extend([value ^ vector for value in words])
                        best = min(value.bit_count() for value in words)
                        assert minimum(word, step, free, masks) == best
                        stats["cosets"] += 1
                        stats["completions"] += len(words)
                    stats["origins"] += 1
    print("span", dict(stats))


def singular_tests():
    stats = Counter()
    for bits in range(3, 8):
        step = 1 << bits
        width = 16*step
        for alpha in (1, 3, 5, 7):
            for low in range(step):
                original = buckets(width, step, alpha, low)
                if bits % 2 == 0:
                    # At valuation bits-2 the residue is alpha mod 4.
                    digit = alpha % 4
                    carry = (low+digit*step//4)//step
                    t = 0 if ((digit-alpha)//4-carry) % 2 == 0 else -alpha
                    assert all((-t) % 16 in high for high in original.values())
                    stats["zero padding"] += len(original)
                for offset in range(16):
                    shifted = {s: {(h+offset) % 16 for h in highs}
                               for s, highs in original.items()}
                    free, masks = freedoms(shifted, step, 16)
                    limit = 5 if bits % 2 else 2
                    assert max(masks) <= limit
                    assert max(mask.bit_count() for mask in masks) <= (2 if bits % 2 else 1)
                    assert sum(bool(m) for m in masks) <= step*(7/8)**((bits+1)//4)
                    stats["row masks"] += step
                    stats["exceptional"] += sum(bool(m) for m in masks)
                if bits % 2 and not set.intersection(*original.values()):
                    stats["no common lift"] += 1
        mask = 5 if bits % 2 else 2
        groups = buckets(width, step, 5, step-1+step*mask)
        free, masks = freedoms(groups, step, 16)
        row = interval(mask, mask)
        assert masks[-1] == mask
        assert row_minimum(row, free[-1], mask) == row.bit_count()
        assert row_minimum(row, free[-1] | (1 << mask), mask) == 0
        stats["sharp"] += 1
    assert stats["no common lift"] > 0
    print("singular", dict(stats))


def clipped_controls():
    stats = Counter()
    for width in (16, 32, 64):
        period = 8*width
        order = period-width-1
        pascals = list(pascal(period))
        for unit in (1, 3, 7):
            alpha = -unit*pow(9, -1, width) % width
            clip = 3*period
            domain = range(-isqrt(clip), isqrt(clip)+1)
            right = [-unit*b(v) % period for v in domain if b(v) < clip]
            for target in (0, 1, 11, 48, 67, 89, 137, 191):
                left = [(-1+unit*(target-f(x))) % period for x in domain if f(x) < clip]
                terms = set()
                for a in left:
                    for beta in right:
                        delta = (a+beta+1) % width
                        if pascals[(a+beta-delta) % period] >> order & 1:
                            terms.symmetric_difference_update([(beta % width, delta)])
                counts = []
                lower = []
                truth = xor_sum(delta == 0 for beta, delta in terms)
                for sigma in range(width):
                    sections = xor_sum(interval((beta+sigma) % width, delta)
                                       for beta, delta in terms)
                    lrow = xor_sum(pascals[(a-sigma) % period] for a in left)
                    rrow = xor_sum(pascals[(beta+sigma) % period] for beta in right)
                    direct = xor_sum(1 << (i % width) for i in set_bits(rrow)
                                     if i <= order and lrow >> (order-i) & 1)
                    assert direct == sections and sections.bit_count() % 2 == truth
                    groups = buckets(width, 8, alpha, sigma-alpha)
                    free, masks = freedoms(groups, 8, width//8)
                    best = minimum(sections, 8, free, masks)
                    assert best <= sections.bit_count() and best % 2 == truth
                    counts.append(sections.bit_count())
                    lower.append(best)
                    stats["entries"] += width
                stats["products", truth] += 1
                stats["strict", truth] += min(lower) < min(counts)
                stats["actual", truth] += min(counts)
                stats["relaxed", truth] += min(lower)
    print("clipped", dict(stats))


def probe_controls():
    stats = Counter()
    for width in (8, 16, 32):
        n = 4
        depth = width*n
        high = list(pascal(depth))
        for edge in (1, 2):
            for left in range(width):
                for right in range(width):
                    for carry in (-1, 0, 1):
                        at = (n*(left-right)-edge+carry) % depth
                        hit = high[at] >> (depth-n) & 1
                        if edge == 2:
                            assert hit == (left == right)
                            stats["channels"] += 1
                        else:
                            stats["edge errors"] += hit != (left == right)
        for unit in range(1, width, 2):
            support = {-unit*b(v) % width for v in range(width)}
            pivots = {}
            for beta in support:
                insert(pivots, 1 << (width-1-beta))
            assert len(pivots) == len(support) >= width//8
            stats["ranks"] += 1

    # Every zero path of fewer than three binary separable probes on 3 by 3 inputs.
    probes = {sum(v << (3*i) for i in set_bits(u)) for u in range(8) for v in range(8)}
    for first in probes:
        for second in probes:
            pivots = {}
            insert(pivots, first)
            insert(pivots, second)
            assert insert(pivots, 0b100010001)
            stats["paths"] += 1
    assert stats["edge errors"]
    print("probes", dict(stats))



def shadow_controls():
    stats = Counter()
    for bits in range(1, 12):
        width = 1 << bits
        squares = {5*w*w % width for w in range(width)}
        sizes = []
        for kappa in range(width):
            possible = 0
            for square in squares:
                s = (kappa+square) % width
                possible |= interval(s, s)
            sizes.append(possible.bit_count())
        stats["origins"] += width
        if bits % 4 == 3:
            assert min(sizes) == (4*width+13)//15
            assert sizes.index(min(sizes)) == (8*width-4)//15
        if bits >= 5:
            assert min(sizes) == width//4+stats[bits-4]
        stats[bits] = min(sizes)
    print("shadows", dict(stats))


def class_controls():
    stats = Counter()
    for bits in range(1, 9):
        width = 1 << bits
        for x, v in ((0, 0), (-4, 3), (3, -8), (-2, -1)):
            p, q = 12*x+3, 18*v-2
            seen = set()
            for t in range(width):
                inverse = pow(9*(1+2*t*t), -1, width)
                dx = -3*t*(q+t*p)*inverse
                dv = t*(p-2*t*q)*inverse
                assert (f(x+dx)+b(v+dv)-f(x)-b(v)) % width == 0
                stats["sign errors"] += (f(x-dx)+b(v+dv)-f(x)-b(v)) % width != 0
                seen.add((v+dv) % width)
                stats["rotations"] += 1
            assert len(seen) == width
    ranges = ((-103, 166), (212, 509), (541, 950))
    for step in (1, 3, 5, 9):
        length = sum(right-left for left, right in ranges)
        eligible = [v for left, right in ranges for v in range(left, right+1) if v % step == 0]
        for selection in range(1, 256):
            points = [v for v in eligible if selection >> (v % 8) & 1]
            for degree in range(1, 7):
                needed = 2*degree+1
                if len(points) <= 2*needed*len(ranges):
                    continue
                width = 1
                while width*step*len(points) < 2*needed*length:
                    width *= 2
                assert width >= 2 and len({v % width for v in points}) >= needed
                stats["spacings"] += 1
    print("classes", dict(stats))


def progression_controls():
    stats = Counter()
    rng = Random(3266)
    for period in (1, 3, 8, 11):
        for size in (18, 90):
            for degree in range(1, 7):
                for power in range(4):
                    # Integral multiples of (w-PM z)^power times a homogeneous form.
                    coeffs = [rng.choice((-3, -1, 1, 2)) for _ in range(degree+1)]
                    scale = period*size
                    numerator = sum(c*scale**(degree-i) for i, c in enumerate(coeffs))
                    assert numerator
                    for xi in (-2, 1, 3):
                        # Evaluate on w = PM z + M xi, away from the real arc if necessary.
                        values = []
                        for z in range(degree+1):
                            w = scale*z+size*xi
                            poly = sum(c*z**i*w**(degree-i) for i, c in enumerate(coeffs))
                            values.append((w-scale*z)**power*poly)
                        for _ in range(degree):
                            values = [y-x for x, y in zip(values, values[1:])]
                        assert values == [factorial(degree)*(size*xi)**power*numerator]
                        stats["leading"] += 1
                # Integer-valued binomial(z,d) has leading spatial coefficient
                # 1/(d! (PM)^d). Both charges are needed in this example.
                denom = factorial(degree)*scale**degree
                stats["period errors"] += denom > factorial(degree)*size**degree
                stats["factorial errors"] += denom > scale**degree
                assert sum((-1)**(degree-z)*comb(degree, z)*comb(z+7, degree)
                           for z in range(degree+1)) == 1
    print("progression", dict(stats))


def divided_controls():
    stats = Counter()
    rng = Random(367)
    for count in range(3, 12):
        for case in range(16):
            nodes = sorted(rng.sample(range(-30, 31), count))
            degree = count+case
            polynomial = [rng.randint(-8, 8) for _ in range(degree)] + [1]
            values = [sum(c*x**j for j, c in enumerate(polynomial)) for x in nodes]
            differences = [Fraction(y) for y in values]
            for k in range(1, count):
                differences = [(v-u)/(nodes[i+k]-nodes[i])
                               for i, (u, v) in enumerate(zip(differences, differences[1:]))]
                assert all(d.denominator == 1 for d in differences)
                assert max(map(abs, differences))*factorial(k) <= 2**k*max(map(abs, values))
                stats["differences"] += len(differences)
            product = [1]
            for x in nodes:
                product = [a-x*b1 for a, b1 in zip([0]+product, product+[0])]
            while len(polynomial) > count:
                lead = polynomial.pop()
                for i in range(count):
                    polynomial[i-count] -= lead*product[i]
            assert polynomial[-1] == differences[0]
            assert [sum(c*x**j for j, c in enumerate(polynomial)) for x in nodes] == values
            stats["remainders"] += 1
        differences = [Fraction(comb(i+5, count-1)) for i in range(count)]
        for k in range(1, count):
            differences = [(v-u)/k for u, v in zip(differences, differences[1:])]
        assert differences == [Fraction(1, factorial(count-1))]
        stats["nonintegral"] += 1
    print("divided", dict(stats))


def estimates():
    # For uniform projected completions one full class gives at least
    # A/8-B/8 independent entries at any origin, via the delta=0 row.
    entropy = 2-.75*log2(3)
    assert 1-entropy > .1887 and (1-entropy)/8-1/64 > .0079
    assert 110730963 < .0001*2**50
    d = 2**25
    covered = R/2+16-log2(10)+2*log2(d)+log2(2*d+1)
    needed = R-7-49116055
    assert needed-covered > 33932051.3
    assert (2**31)//2*30 > 2**31+6*R+12
    print("class log bounds", covered, needed-covered)
    for count in (1, 7, 16):
        order = count*d
        bits = (2*order**2-1).bit_length()
        period_bits = bits*isqrt(2*order*(bits+1))
        log_height = 6*R+12
        initial = 2*order+16*order**4*(log2(order)+log_height)
        ratio = R-68392615-log2(18)
        per_run = 6+2*log2(order+6)+(ratio+period_bits)/2
        assert log2(initial) < 152
        assert log2(2*(order+3))+period_bits < per_run-100
        required = R-7-68392615-per_run-3  # Four exceptional choices, rounded up.
        assert required > 41364160
        print("recurrence", count, period_bits, log2(initial), per_run, required)
    year = 365.25*86400
    remaining = year-75*86400-1-4700*4*56-.0010003*7340032-2444125.938668-2555016.357668
    print("parity seconds", remaining)


if __name__ == "__main__":
    span_tests()
    singular_tests()
    clipped_controls()
    probe_controls()
    shadow_controls()
    class_controls()
    progression_controls()
    divided_controls()
    estimates()
