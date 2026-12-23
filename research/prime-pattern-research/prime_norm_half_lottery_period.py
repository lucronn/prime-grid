"""Exact complete periods, twisted wraps and the first surviving Taylor terms."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import reduce
from itertools import product
from math import isqrt
from operator import xor

from prime_norm_half_lottery_hasse import pascal
from prime_norm_half_lottery_pull import first, second
from prime_norm_half_lottery_whole import parameters
from theta_decode import Field


CUBE = (1, 2, 3)  # 1, xi, 1+xi in the basis (1,xi).


def multiply(a, b):
    if a == 0 or b == 0:
        return 0
    return CUBE[(CUBE.index(a)+CUBE.index(b)) % 3]


def bounds():
    s, d, height = 166_096_400, 117_521_287, 332_192_840
    excess = Fraction(6*2**27, 3*2**55)
    assert excess == Fraction(1, 2**27)
    lower = Fraction(7, 8)
    upper = lower+Fraction(2*2**40, 96*2**56)+(1+excess)/3
    assert upper < Fraction("1.21") < Fraction(4, 3)
    assert 96*upper < 128
    assert Fraction(7, 2)*(1+excess)**2+Fraction(1, 2**40) < lower+Fraction(8, 3)
    divisor_bits = Fraction(height, 20)+29*1024+2**19
    assert divisor_bits < 17_200_000
    collision = s+64+2*17_200_000+25+d+65-height
    assert collision < -14_000_000
    print("length excess bound, upper degree, collision exponent", excess, float(upper), collision)
    for width, capacity in ((23, 3), (24, 5), (25, 10)):
        terms = width*sum(2**j.bit_count() for j in range(2*capacity))
        shifts = width*2*capacity
        print("width, subset products, shifts, order exponent", width, terms, shifts, s+width+4)


def positive_count(e):
    total = 0
    label = 96*e+31
    for x in range(1, isqrt(label//4)+1):
        rem = label-4*x*x
        y = isqrt(rem//3)
        total += y > 0 and 3*y*y == rem
    return total


def product_bits(left, right, period):
    """Form the ordinary product, then reduce by R^(2M) + R^M + 1."""
    mask = (1 << period)-1
    packed = reduce(xor, (1 << value for value in right), 0)
    value = reduce(xor, (packed << degree for degree in left), 0)
    low, high = value & mask, (value >> period) & mask
    assert value.bit_length() <= 3*period
    last = value >> (2*period)
    return low ^ last, high ^ last


def cyclic():
    stats = Counter()
    cases = ((128, 2, 5), (256, 4, 5), (256, 2, 11), (512, 2, 21),
             (512, 4, 11), (1024, 4, 21), (1024, 2, 43), (2048, 4, 45))
    for n, slots, u in cases:
        block = 4*slots
        length = 3*block*u
        stride = 4*n*u
        period = block*stride
        dyadic = 4*n*block
        dilation = pow(u, -1, dyadic)
        twist = pow(dyadic, -1, 3)
        axis = range(-length//2, length//2)
        left = [first(v, branch) for branch in (0, 1) for v in axis]
        right = [second(t) for t in axis]
        assert len({a % (4*n) for a in left}) == 2*length
        second_by_low = {b % (4*n): b for b in right}
        assert len(second_by_low) == length
        outside = min(func(v) for v in (-length//2-1, length//2)
                      for func in (lambda x: first(x, 0), lambda x: first(x, 1), second))
        maximum = max(left)+max(right)
        raw = product_bits(left, right, period) if n <= 512 else None
        start = 7*n*n//8
        adjusted = max(start, maximum-2*period)
        for control, begin in ((True, start), (False, adjusted)):
            for e in range(begin+1, begin+21):
                if (96*e+31) % 5 != 2:
                    continue
                upper = e+(slots-1)*stride
                assert upper < outside and upper < period
                if not control:
                    assert e+2*period > maximum
                counts = Counter()
                keys = defaultdict(list)
                for a in left:
                    b = second_by_low.get((e-a) % (4*n))
                    if b is None:
                        continue
                    j, remainder = divmod(a+b-e, stride)
                    if not remainder:
                        counts[j] += 1
                        keys[a % u].append((a, b))
                for i in range(slots):
                    target = e+i*stride
                    assert counts[i] == positive_count(target)
                    wrapped = 0
                    for (a, b) in (pair for group in keys.values() for pair in group):
                        delta = a+b-target
                        if delta % u or dilation*delta % dyadic:
                            continue
                        assert delta % period == 0
                        phase = CUBE[twist*(delta//u) % 3]
                        assert phase == CUBE[delta//period % 3]
                        wrapped ^= phase
                    if raw is not None:
                        low, high = raw
                        assert wrapped == ((low >> target) & 1)+2*((high >> target) & 1)
                        stats["binary products"] += 1
                    actual = counts[i] % 2
                    if control:
                        stats["uncorrected outside bound"] += e+2*period <= maximum
                        stats["uncorrected twist errors"] += wrapped & 1 != actual
                    else:
                        assert wrapped == actual+2*(counts[i+block] % 2)
                        stats["verified slots"] += 1
                        stats["omitted twist"] += (wrapped >> 1) & 1
                        stats["true hits"] += counts[i]
                        stats["shared key hits"] += sum(a+b == target for group in keys.values()
                                                        if len(group) > 1 for a, b in group)
                    stats["positive counts"] += 1
        stats["sizes"] += 1
    print("actual circles", dict(stats))
    assert stats["omitted twist"] and stats["true hits"]


def phase_add(word, power, value, u, twist):
    turn, residue = divmod(power, u)
    word[residue] ^= multiply(value, CUBE[turn*twist % 3])


def point_add(profile, power, u, twist, dilation, order):
    turn, residue = divmod(power, u)
    phase = CUBE[turn*twist % 3]
    index = dilation*power % order
    for bit in range(2):
        if phase >> bit & 1:
            profile[residue][bit] ^= 1 << index


def coefficients(profile, order, through):
    out = [[0]*len(profile) for _ in range(through+1)]
    for r, planes in enumerate(profile):
        a, b = (pascal(p, order) for p in planes)
        for index in range(through+1):
            out[index][r] = (a >> index & 1)+2*(b >> index & 1)
    return out


def first_profile(start, branch, u, block, twist=1, dilation=1):
    order = 2*block
    raw = [[0, 0] for _ in range(u)]
    for v in range(start, start+3*u*block):
        point_add(raw, first(v, branch), u, twist, dilation, order)
    coeffs = coefficients(raw, order, block+1)
    assert all(not any(row) for row in coeffs[:block])
    leading = [0]*u
    for v in range(start+u, start+2*u):
        phase_add(leading, first(v, branch), 1, u, twist)
    assert coeffs[block] == leading
    return leading, coeffs[block+1]


def second_profile(start, u, block, twist=1, dilation=1):
    order = 2*block
    raw = [[0, 0] for _ in range(u)]
    for t in range(start, start+3*u*block):
        point_add(raw, second(t), u, twist, dilation, order)
    coeffs = coefficients(raw, order, block)
    assert all(not any(row) for row in coeffs[:block-1])
    critical = -3*pow(16, -1, 3*u) % (3*u)
    leading, following = [0]*u, [0]*u
    phase_add(leading, second(critical), 1, u, twist)
    assert coeffs[block-1] == leading
    for t in range(start, start+3*u):
        if (t+(9*u*dilation-1)//2) % 2:
            phase_add(following, second(t), 1, u, twist)
    assert coeffs[block] == following
    return leading, following


def add(a, b):
    return [x ^ y for x, y in zip(a, b)]


def contraction(a, b, target, twist=1):
    """Constant coefficient of X^(-target) a(X)b(X) in X^U = xi^twist."""
    u = len(a)
    total = 0
    for i, value in enumerate(a):
        signed_turn, j = divmod(target-i, u)
        total ^= multiply(multiply(value, b[j]), CUBE[-signed_turn*twist % 3])
    return total


def prefixes():
    stats = Counter()
    for u, block, twist, dilation in product((1, 3, 5, 9, 15, 25, 27), (4, 8, 16), (1, 2), (1, 3)):
        for start in (0, 1, -3*u*block//2, -3*u*block//2+1):
            a = first_profile(start, 0, u, block, twist, dilation)[0]
            b = first_profile(start, 1, u, block, twist, dilation)[0]
            leading, following = second_profile(start, u, block, twist, dilation)
            old = [0]*u
            for t in range(start, start+3*u):
                if (t+(3*dilation-1)//2) % 2:
                    phase_add(old, second(t), 1, u, twist)
            stats["wrong carry"] += old != following
            assert any(add(a, b))
            assert sum(map(bool, leading)) == 1
            short = [0]*u
            for t in range(start, start+3*u*block-1):
                phase_add(short, second(t), 1, u, twist)
            assert any(short)
            stats["profiles"] += 1
            stats["nonzero subsequent B"] += any(following)
    print("complete profiles", dict(stats))
    assert stats["wrong carry"]


def boundaries():
    stats = Counter()
    for u, block in product((5, 15, 25, 35, 45), (8, 16)):
        first_rows = [first_profile(r, 0, u, block) for r in range(u+1)]
        other = first_profile(0, 1, u, block)
        left = [add(row[0], other[0]) for row in first_rows]
        upper = [add(row[1], other[1]) for row in first_rows]
        second_rows = [second_profile(t, u, block) for t in range(u+1)]
        base = second_rows[0][0]
        centered = (-3*pow(16, -1, 3*u)) % (3*u)-(3*u-1)//2
        symmetric = second_profile(centered, u, block)[1]
        assert not any(symmetric) or symmetric == base
        for e in range(u):
            stats["unguarded leading"] += bool(contraction(left[0], base, e))
        for e in [e for e in range(15) if (96*e+31) % 5 == 2]:
            for a, high in zip(left, upper):
                assert contraction(a, base, e) == contraction(high, base, e) == 0
                assert contraction(a, symmetric, e) == 0
                stats["critical exclusions"] += 1
            values = [[contraction(a, row[1], e) for row in second_rows] for a in left]
            for r, t in product(range(u), repeat=2):
                value = values[r][t] ^ values[r+1][t] ^ values[r][t+1] ^ values[r+1][t+1]
                difference = first(r, 0)+second(t)-e
                expected = CUBE[difference//u % 3] if difference % u == 0 else 0
                assert value == expected
                stats["mixed differences"] += 1
                stats["nonzero mixed"] += bool(value)
    print("boundary projection", dict(stats))
    assert stats["unguarded leading"] and stats["nonzero mixed"]


def circuits():
    field = Field(8)
    stats = Counter()
    for width in range(1, 6):
        size = 1 << width
        previous = [[int(j == 0)] for j in range(20)]
        for index in range(width):
            basis = 1 << index
            current = []
            for j in range(20):
                row = previous[j].copy()
                for position in range(basis):
                    value = 0
                    for r in range(j+1):
                        if r & j == r:
                            value ^= field.mul(field.power(basis, j-r), previous[r][position])
                    row.append(value)
                current.append(row)
            previous = current
        for j, row in enumerate(previous):
            assert row == [field.power(i, j) for i in range(size)]
            stats["tag coefficients"] += size
        # rho^(4n)=xi^(-1).  Check the proposed inverse in this algebra.
        inverse = [offset+turn*size for turn in range(4) for offset in (0, 1)]
        answer = [0]*(4*size)
        for i in range(size):
            for j in inverse:
                turn, residue = divmod(i+j, len(answer))
                answer[residue] ^= multiply(CUBE[-turn % 3], CUBE[2])
        assert answer == [1]+[0]*(4*size-1)
        stats["window inverses"] += 1
    print("tag circuits", dict(stats))


def capped_prices():
    lower = Fraction(1, 16)
    upper = Fraction(1, 2)*(1+Fraction(1, 2**27))
    assert upper+Fraction(2, 128) < 1
    assert 166_097_333-4 >= 166_096_420+909
    assert 2*(203+222) < 983
    assert 2*Fraction(17321, 10000)**2 > 6
    ratio = 2*Fraction(17321, 10000)/Fraction(31415, 10000)
    assert 6*ratio*(1+Fraction(1, 2**27))+Fraction(1, 2**80) < Fraction("6.62")
    assert lower == Fraction(96*2**16, 3*2**25)
    assert 107_335_393+242+110 < 117_522_231
    for cap, mean, price in ((2**27, 1, Fraction(".05")), (2**30, Fraction("6.62"), Fraction(".005"))):
        score = Fraction(".82291974")-Fraction(2**25, cap)*mean-Fraction(1, 2**128)
        assert score > Fraction(".5")
        # The earlier integer seconds already round down. Allow another second for 16 bytes.
        budget = [int(limit-1-cap*price) for limit in (16_126_011, 17_658_721)]
        print("cap, floor, seconds after hypothetical fee", cap, float(score), budget)


def annulus():
    stats = Counter()
    for n in (64, 128, 256, 512):
        axis = range(-n//2, n//2)
        width = n//16
        pieces = [range(i, i+width) for i in range(-n//2, n//2, width)]
        table = Counter(first(v, branch)+second(t) for branch in (0, 1) for v in axis for t in axis)
        for odd in (1, 5):
            step = 4*n*odd
            start = 7*n*n//8
            origins = [e for e in range(start+1, start+11) if (96*e+31) % 5 == 2] if odd == 5 else [start+1, start+2]
            for e in origins:
                points = Counter()
                for total, count in table.items():
                    z, remainder = divmod(total-e, step)
                    if not remainder:
                        points[z] = count
                tiles = []
                for branch, xs, ys in product((0, 1), pieces, pieces):
                    aa = [first(x, branch) for x in xs]
                    bb = [second(y) for y in ys]
                    matches = sum((a+b-e) % step == 0 for a in aa for b in bb)
                    tiles.append((min(aa)+min(bb), max(aa)+max(bb), matches))
                for slots, b in product((2, 4), range(3)):
                    h0 = n//(12*slots*odd)+1
                    h = h0+(h0 % 2 == 0)+2*b
                    end = e+slots*h*step
                    band = Counter()
                    full = Counter()
                    for z, count in points.items():
                        i, a = divmod(z, h)
                        full[a] += count
                        if 0 <= i < slots:
                            band[a] += count
                    for a in range(h):
                        assert band[a] == sum(table[e+step*(a+i*h)] for i in range(slots))
                        stats["anchors"] += 1
                    assert sum(full.values()) == sum(points.values())
                    mass = sum(band.values())
                    low = sum(count for x, y, count in tiles if e <= x and y < end)
                    high = sum(count for x, y, count in tiles if x < end and e <= y)
                    assert low <= mass <= high
                    stats["tiles"] += len(tiles)
                    stats["tight lower"] += low == mass
                    stats["tight upper"] += high == mass
                    stats["wrong cut"] += points[slots*h] != 0
                    stats["wrong mean"] += Fraction(mass, h) != mass
                    stats["bands"] += 1
    print("annular partition", dict(stats))
    assert stats["wrong cut"] and stats["wrong mean"]


def weighted_pairs():
    from flint import fmpz

    q, depth = 128*16*15, 8
    classes = [c for c in range(depth-1, q, 2*depth) if c % 15 == 7]
    stats = Counter()
    for h0 in (3, 7):
        slopes = list(range(h0, h0+8, 2))
        flags = {(z, c): int(fmpz(q*(1+z)+c).is_prime())
                 for z in range(4*slopes[-1]) for c in classes}
        for i in range(4):
            for j in range(i+1, 4):
                direct = sum(Fraction(sum(flags[a+i*h, c]*flags[a+j*h, c]
                                           for a in range(h) for c in classes), h) for h in slopes)
                joint = Fraction(0)
                wrong = Fraction(0)
                for z in range(4*slopes[-1]):
                    valid = [h for h in slopes if i*h <= z < (i+1)*h]
                    if not valid:
                        stats["empty"] += 1
                        continue
                    assert valid == list(range(valid[0], valid[-1]+1, 2))
                    prefix = 0
                    for index, h in enumerate(valid):
                        prefix += sum(flags[z, c]*flags[z+(j-i)*h, c] for c in classes)
                        next_weight = Fraction(1, h+2) if index+1 < len(valid) else 0
                        joint += prefix*(Fraction(1, h)-next_weight)
                        stats["prefixes"] += 1
                    wrong += Fraction(prefix, valid[0])
                assert joint == direct
                stats["pair panels"] += 1
                stats["wrong weight"] += wrong != joint
    for bits in range(4, 10):
        length = 1 << bits
        for h in range(3, 16, 2):
            counts = Counter(j*h//length for j in range(length))
            variation = sum(abs(Fraction(counts[a], length)-Fraction(1, h)) for a in range(h))/2
            assert variation <= Fraction(h, length)
            stats["sampling"] += 1
    print("weighted pairs", dict(stats))
    assert stats["wrong weight"] and stats["empty"]


def short_boxes():
    stats = Counter()
    for n in (256, 512, 1024, 2048):
        slots = 4
        block = 4*slots
        u = n//(2*block)+1
        length = 2*block*u
        stride = 4*n*u
        period = block*stride
        origin = 49*n*n//64
        for cut in (True, False):
            vlen, tlen = (15*length//16, 13*length//16) if cut else (length, length)
            vs, ts = range(-vlen//2, vlen//2), range(-tlen//2, tlen//2)
            left = [first(v, branch) for branch in (0, 1) for v in vs]
            right = [second(t) for t in ts]
            lookup = {value % (4*n): value for value in right}
            assert len(lookup) == tlen
            maximum = max(left)+max(right)
            outside = min([first(v, branch) for v in (-vlen//2-1, vlen//2) for branch in (0, 1)]
                          +[second(t) for t in (-tlen//2-1, tlen//2)])
            if n <= 512:
                packed = reduce(xor, (1 << value for value in right), 0)
                poly = reduce(xor, (packed << degree for degree in left), 0)
                assert poly.bit_length() <= 2*period
                folded = poly ^ (poly >> period)
            for e in range(origin+1, origin+21):
                if (96*e+31) % 5 != 2:
                    continue
                assert e+(slots-1)*stride < min(period, outside)
                for i in range(slots):
                    target = e+i*stride
                    sums = Counter()
                    for degree in left:
                        partner = lookup.get((target-degree) % (4*n))
                        if partner is not None:
                            sums[degree+partner] += 1
                    exact = positive_count(target)
                    assert exact == sums[target]
                    cyclic_count = sum(sums[d] for d in range(target, maximum+1, period))
                    shorter = sum(sums[d] for d in range(target % (period//2), maximum+1, period//2))
                    if n <= 512:
                        assert cyclic_count % 2 == folded >> target & 1
                        stats["ordinary products"] += 1
                    if cut:
                        if target+period > maximum:
                            assert exact == cyclic_count
                            stats["guaranteed"] += 1
                        else:
                            stats["outside guarantee"] += 1
                            stats["extra terms"] += cyclic_count-exact
                        stats["half period errors"] += shorter % 2 != exact % 2
                        stats["short errors"] += cyclic_count % 2 != exact % 2
                    else:
                        stats["uncut errors"] += cyclic_count % 2 != exact % 2
    print("shortened real cuts", dict(stats))
    assert stats["guaranteed"] and stats["uncut errors"] and stats["half period errors"]


def short_cost():
    relative = 1+Fraction(1, 2**27)
    assert Fraction(3, 32) <= Fraction(96*2**16, 2*2**25)
    assert Fraction(3, 4)*relative+Fraction(2, 128) < 1
    start = Fraction(49, 64)
    end = start+relative/2+Fraction(1, 2**40)
    assert end < Fraction(4, 3)
    feasible = []
    for xv, yt in product(range(1, 18), repeat=2):
        a = Fraction(3*xv*xv, 2*16**2)
        b = Fraction(2*yt*yt, 16**2)
        if end < min(a, b)-Fraction(1, 2**40) and (a+b)*relative**2+Fraction(1, 2**40) < start+2:
            feasible.append((xv, yt))
    assert feasible == [(15, 13)]
    ratio = 2*Fraction(17321, 10000)/Fraction(31415, 10000)
    raw = 4*Fraction(15*13, 16**2)*relative*ratio+Fraction(1, 2**80)
    assert raw < Fraction("3.36")
    score = Fraction(".82291974")-Fraction("3.36")/16-Fraction(1, 2**128)
    assert score > Fraction(".6129")
    print("feasible lengths, mean upper, floor", feasible, float(raw), float(score))
    print("hypothetical seconds after raw cap",
          [int(limit-1-Fraction(2**29, 200)) for limit in (16_126_011, 17_658_721)])


def ordinary_prefix():
    stats = Counter()
    for u, chunk in product((1, 3, 5, 9, 15, 25), (2, 4, 8)):
        for origin in (0, -1):
            start = origin*15*u*chunk//2
            first_words = []
            for branch in (0, 1):
                words = [0]*u
                for v in range(start, start+15*u*chunk):
                    a = first(v, branch)
                    words[a % u] ^= 1 << (a % chunk)
                first_words.append([pascal(word, chunk) for word in words])
            assert first_words[0] == first_words[1]
            assert any(first_words[0])
            start = origin*13*u*chunk//2
            words = [0]*u
            for t in range(start, start+13*u*chunk):
                b = second(t)
                words[b % u] ^= 1 << (b % chunk)
            fixed = -9*pow(32, -1, u) % u
            assert [pascal(word, chunk) for word in words] == [
                int(j == fixed) << (chunk-1) for j in range(u)]
            stats["low profiles"] += 1
    print("ordinary alignment", dict(stats))


def mask_orders():
    from itertools import permutations
    from unittest.mock import patch

    from theta_decode import MODULI

    stats = Counter()
    with patch.dict(MODULI, {25: 0x9}):
        for width, capacity in ((23, 3), (24, 5), (25, 10)):
            degree = max(j.bit_count() for j in range(1, 2*capacity, 2))
            exponent = 2**degree-1
            field = Field(width)
            basis = [1 << j for j in range(width-degree, width)]
            determinant = 0
            for perm in permutations(basis):
                term = 1
                for j, value in enumerate(perm):
                    term = field.mul(term, field.power(value, 1 << j))
                determinant ^= term
            top = [i << (width-degree) for i in range(1 << degree)]
            assert determinant == reduce(xor, (field.power(i, exponent) for i in top), 0)
            assert determinant
            stats["physical determinants"] += 1
            print("width, degree, order, leading coefficient", width, degree, 2**(width-degree)-1, determinant)
            toy = Field(8)
            for bits in range(degree, 9):
                size = 1 << bits
                least = size
                for power in range(1, 2*capacity, 2):
                    values = [toy.power(i, power) for i in range(size)]
                    for j in range(8):
                        raw = sum(((value >> j) & 1) << i for i, value in enumerate(values))
                        profile = pascal(raw, size)
                        if profile:
                            least = min(least, (profile & -profile).bit_length()-1)
                        stats["planes"] += 1
                assert least == 2**(bits-degree)-1
                stats["toy orders"] += 1
    print("mask order checks", dict(stats))


if __name__ == "__main__":
    parameters()
    bounds()
    cyclic()
    prefixes()
    boundaries()
    circuits()
    capped_prices()
    annulus()
    weighted_pairs()
    short_boxes()
    short_cost()
    ordinary_prefix()
    mask_orders()
