"""Translated endpoint sums and a sharp common-dilation pairing for signed ranks."""

from collections import Counter, defaultdict
from itertools import combinations
from math import gcd
from random import Random

from pell import floor_sum
from primitive import divide, multiply
from prime_norm_half_jump import rank
from prime_norm_window_bilateral import POLYS, WHEEL, psi, shift_code
from prime_norm_window_joint import even_root, tag, value


def histogram(size, modulus):
    """Fold the two real intervals independently before taking their product."""
    first = Counter()
    second = Counter()
    for x in range(1-61*size, 61*size):
        first[value(2*x, 0) % modulus] ^= 1
    for v in range(1-29*size, 29*size):
        second[psi(v) % modulus] ^= 1
    result = Counter()
    for x, a in first.items():
        for v, b in second.items():
            result[(x+v) % modulus] ^= a & b
    return result


def rotate(bits, increment, width):
    step = increment % width
    return ((bits << step) | (bits >> (width-step))) & ((1 << width)-1)


def next_bit():
    stats = Counter()
    for total in (64, 4096):
        alpha = (total-1)//9
        for size in (total, total//2):
            width = 8*size
            first = 0
            # Count representatives in the actual open intervals, residue by residue.
            for x in range(width):
                count = (61*size-1-x)//width-(-61*size-x)//width
                if count % 2:
                    first ^= 1 << (value(2*x, 0) % width)
            raw = 0
            for v in range(width):
                count = (29*size-1-v)//width-(-29*size-v)//width
                if count % 2:
                    raw ^= rotate(first, psi(v), width)
            middle = range(1-size, size)
            small = sum(1 << (value(2*x, 0) % (4*size)) for x in middle)
            large = sum(1 << (value(2*x, 0) % width) for x in middle)
            fringe = {psi(-2*t) % (4*size) for t in range((alpha+1)//2, alpha)}
            assert len(fringe) == (total-10)//18 and len(fringe) % 2
            extra = rotate(large, -2*size, width)
            partial = 0
            for delta in fringe:
                partial ^= rotate(small, delta, 4*size)
            repeated = partial | (partial << (4*size))
            valid = ((1 << width)-1)//255 << 6
            assert not (raw ^ repeated ^ extra) & valid
            stats["words"] += 1
            stats["residuals"] += len(fringe)
            stats["classes"] += valid.bit_count()
            stats["missing boundary"] += ((raw ^ repeated) & valid).bit_count()
            stats["missed toggle"] += ((raw ^ repeated ^ extra ^ valid) & valid).bit_count()
    assert stats["missing boundary"] and stats["missed toggle"] == stats["classes"]
    print("8S", dict(stats))


def endpoints():
    stats = Counter()
    for size in (4, 8, 16, 32, 64):
        for width in (size, 2*size, 4*size):
            raw = histogram(size, width)
            for y in range(width):
                if width == size:
                    expected = y == 0
                elif width == 2*size:
                    expected = y != size
                else:
                    root = even_root(y-2*size, width)//2
                    expected = min(root, width-root) < size
                assert raw[y] == expected
                stats["classes"] += 1
                stats["missing endpoints"] += expected
            # Isolate every possible rank in a translated chart.
            h, length = 64, 1 << 22
            for b, n in ((4, 7), (2, 8)):
                offsets = [(h*i-6*h*h*i*i) % length for i in range(n)]
                for i, current in enumerate(offsets):
                    translated = [(gap-current-1) % length for gap in offsets]
                    assert [l for l, gap in enumerate(translated) if gap >= length-width] == [i]
                    j = (n-1)//2-i
                    word = 1 | tag([(0, 0, j)], b, 1) << 1
                    for seed in (0, 1, size, 19):
                        unit = 5+2*seed
                        inv = pow(unit, -1, width)
                        y = (seed+unit*current) % width
                        terms = [((z-y)*inv-1) % width for z, bit in raw.items() if bit]
                        total = 0
                        for low in range(width):
                            k = length-width+low
                            assert all((gap & k == k) == (l == i)
                                       for l, gap in enumerate(translated))
                            if sum((s & low) == s for s in terms) % 2:
                                total ^= word
                            stats["live masks"] += 1
                        assert total == word*raw[y]
                        stats["subcubes"] += 1
    print("endpoints", dict(stats))


def close_units(values, period, limit):
    """Every odd e giving an edge solves a small signed linear congruence."""
    result = set()
    for a, b in combinations(values, 2):
        step = a-b
        divisor = gcd(step, period)
        width = period//divisor
        inv = pow(step//divisor, -1, width)
        bound = (limit-1)//divisor
        for rhs in range(-bound, bound+1):
            if rhs % 2:
                start = rhs*inv % width
                result.update(range(start, period, width))
    return result


def close_graphs():
    for h, high in ((8, 32), (512, 512)):
        for n in (7, 8):
            period = h*high
            limit = 8*(n+1)
            values = [(i-6*5*h*i*i) % period for i in range(n)]
            pairs = list(combinations(range(n), 2))

            def edges(e):
                points = [e*v % period for v in values]
                return [(i, j) for i, j in pairs if
                        min(abs(points[i]-points[j]), period-abs(points[i]-points[j])) < limit]

            units = close_units(values, period, limit)
            if h == 8:
                assert units == {e for e in range(1, period, 2) if edges(e)}
            stats = Counter()
            for e in units:
                near = edges(e)
                assert near
                stats["edges"] += len(near)
                stats["different sums"] += len({i+j for i, j in near}) > 1
                stats["nonmatching"] += len({x for ij in near for x in ij}) < 2*len(near)
                if h == 512:
                    assert len({e*v % 8 for v in values}) == n
                    assert (n-1)*limit < h
                    assert (high//2) > 4*4*8
                    assert len(near) <= n//2
            if h == 512:
                assert stats["different sums"] == stats["nonmatching"] == 0
            else:
                assert stats["different sums"] and stats["nonmatching"]
            print("close", h, n, period//2, len(units), dict(stats))


def shifted_slices():
    rng = Random(258)
    stats = Counter()
    low, high = 8, 64
    half = high//2
    for _ in range(192):
        shifts = rng.randrange(1, 9)
        count = rng.randrange(1, 6)
        words = [0]*low
        for _ in range(count):
            f = rng.getrandbits(low)
            g = rng.getrandbits(high)
            delta = rng.randrange(high*low)
            orientation = rng.choice((-1, 1))
            for i in range(low):
                for j in range(high):
                    x = (orientation*(i+low*j)+delta) % (low*high)
                    if f >> (x % low) & g >> (x//low) & 1:
                        words[i] ^= 1 << j
        free = [rng.getrandbits(half) for _ in range(low)]

        def translated_rank(rows):
            folded = [(x ^ (x >> half)) % (1 << half) for x in rows]
            return rank(((x << s) | (x >> (half-s))) % (1 << half)
                        for x in folded for s in range(shifts))

        actual = translated_rank(words)
        assert actual <= count*(shifts+1)
        assert actual == translated_rank([w ^ z ^ (z << half) for w, z in zip(words, free)])
        stats["one extra shift needed"] += actual > count*shifts
        stats["panels"] += 1
    assert stats["one extra shift needed"]
    print("translation", dict(stats))


def pairing():
    rng = Random(20261220)
    for width, n, center, offset in ((16, 65535, 65535, 0), (13, 65528, 65527, 4)):
        order = (1 << width)-1
        powers = [1]
        for _ in range(1, order):
            powers.append(shift_code(powers[-1], 1, POLYS[width]))
        assert len(set(powers)) == order and shift_code(powers[-1], 1, POLYS[width]) == 1
        tags = [powers[((n-1)//2+(width == 13)-i) % order] for i in range(n)]
        groups = defaultdict(list)
        high_period = 1 << 2867
        for i in range(n):
            low = i+offset
            assert 0 <= low < 65536
            high = 3*WHEEL*i*(center-i)
            assert 0 <= high < high_period
            # Store the small factor only, the wheel multiplier is common.
            groups[i*(center-i)].append(i)
        stats = Counter()
        marks = [rng.getrandbits(1) for _ in range(n)]
        expected = parity = answer = wrong = 0
        for i, marked in enumerate(marks):
            expected ^= tags[i]*marked
        for group in groups.values():
            assert len(group) in (1, 2)
            i = group[0]
            if len(group) == 1:
                assert width == 16 and i == 0
                answer ^= tags[i]*marks[i]
                wrong ^= tags[i]*marks[i]
                parity ^= marks[i]
                stats["single"] += 1
                continue
            j = group[1]
            assert i+j == center
            a, b = i+offset, j+offset
            assert a ^ b == 65535
            assert (a ^ (32767*(a >> 15))) ^ (b ^ (32767*(b >> 15))) == 32768
            word = tags[i]*marks[i] ^ tags[j]*marks[j]
            answer ^= word
            wrong ^= tags[j]*marks[i] ^ tags[i]*marks[j]
            parity ^= word in (tags[i], tags[j])
            assert (word in (tags[i], tags[j])) == (marks[i] ^ marks[j])
            stats["pairs"] += 1
            stats["equal tags"] += tags[i] == tags[j]
        assert answer == expected and parity == (sum(marks) & 1) and wrong != expected
        assert stats["equal tags"] == (4 if width == 13 else 0)
        assert len(groups) == (n+1)//2
        allowance = 18997023 if width == 16 else 2276072
        print("physical", width, len(groups), dict(stats), n-stats["equal tags"],
              "seconds per weighted probe", allowance/(256*len(groups)))


def direct_dilation():
    stats = Counter()
    h, wheel = 512, 5
    length = 2*h*h*512
    for n, center, offset in ((15, 15, 0), (12, 11, 2)):
        for i in range(n):
            source = h*i-6*wheel*h*h*i*i
            e = pow(1-6*wheel*h*center, -1, length)
            actual = (e*source+h*offset) % length
            expected = (h*(i+offset)+6*wheel*h*h*i*(center-i)) % length
            assert actual == expected
            stats["wrong sign"] += (pow(1+6*wheel*h*center, -1, length)*source
                                    +h*offset) % length != expected
            stats["positions"] += 1
    assert stats["wrong sign"]
    for w, n in enumerate((65535, 65528)):
        h = 1 << 3000
        length = (2*h*h) << 2867
        step = 6*WHEEL*h
        q = step//(4 >> w)
        m = q*((2 >> w)*n-1)
        center = n-w
        inv = pow(WHEEL*(1+2*m-step*center), -1, length)
        for i in (0, 1, n//2-1, n//2, n-2, n-1):
            delta = step*i*(1+2*m-step*i)//6
            assert delta*inv % length == h*i+6*WHEEL*h*h*i*(center-i)
            stats["wheel positions"] += 1
    print("dilation", dict(stats))


def floor_parity(n, slope, start, modulus, ratio, poly):
    """Euclidean floor word from inverse_lift, with a dual-number height."""
    def product(x, y):
        return divide(multiply(x, y), poly)[1]

    def compose(left, right):
        factor, rise, plain, marked = left
        scale, step, base, part = right
        return (product(factor, scale), rise ^ step, plain ^ product(factor, base),
                marked ^ product(factor, part ^ (base if rise else 0)))

    def repeat(word, times):
        result = (1, 0, 0, 0)
        while times:
            if times & 1:
                result = compose(result, word)
            word = compose(word, word)
            times >>= 1
        return result

    def evaluate(a, b, m, count, x, y):
        quotient, a = divmod(a, m)
        initial, b = divmod(b, m)
        prefix = repeat(y, initial)
        x = compose(x, repeat(y, quotient))
        height = (a*count+b)//m
        if not height:
            return compose(prefix, repeat(x, count))
        last = (m*height-b+a-1)//a
        middle = evaluate(m, m-b+a-1, a, height-1, y, x)
        suffix = compose(y, repeat(x, count-last))
        return compose(prefix, compose(middle, suffix))

    # Height is needed modulo two, including for negative initial heights.
    return evaluate(slope, start % (2*modulus), modulus, n,
                    (ratio, 0, 1, 0), (1, 1, 0, 0))[3]


def shared_endpoints():
    stats = Counter()
    h = 1 << 3000
    size = h << 1427
    for w, n in enumerate((65535, 65528)):
        width = 16 if w == 0 else 13
        poly = POLYS[width]
        q = 6*WHEEL*h//(4 >> w)
        m = q*((2 >> w)*n-1)
        base = (-2*pow(9, -1, h)) % h + 101*h
        fringe = (size << w)//12
        for modulus, z in ((4*size, base-2*size), (8*size, base+2*size),
                           (4*size, base-psi(-2*fringe))):
            root = even_root(z, modulus)//2
            scale = modulus//h
            radius = size//h
            slope = WHEEL*pow(4*root+1, -1, scale) % scale
            for i in (0, 1, n//2, n-2, n-1):
                delta = WHEEL*h*i*(1+2*m-6*WHEEL*h*i)
                exact = even_root(z+delta, modulus)//2
                assert exact == (root+h*slope*i) % modulus
                stats["inverse"] += 1
                stats["wrong derivative"] += exact != (root+h*WHEEL*i) % modulus
            for ratio in (1, shift_code(1, -1, poly)):
                result = 0
                for change in (-size, size):
                    initial = (root+change)//h
                    # A whole two periods can be removed from either intercept.
                    result ^= floor_parity(n, slope, initial-2*scale, scale, ratio, poly)
                direct = 0
                weight = 1
                position = root//h
                for _ in range(n):
                    if position < radius or position >= scale-radius:
                        direct ^= weight
                    position = (position+slope) % scale
                    if ratio != 1:
                        weight = shift_code(weight, -1, poly)
                assert result == direct
                stats["words"] += 1
                stats["ranks"] += n
    assert stats["wrong derivative"]
    print("shared endpoint", dict(stats))


def residual_classes():
    stats = Counter()
    total = 4096
    alpha = (total-1)//9
    for w, n in enumerate((7, 8)):
        size = total >> w
        step = 1 << (size.bit_length()//2)
        modulus = size//step
        h = 4*step
        base = 6+8*17
        used = set()
        for a in range(step):
            mate = (alpha-a) % step
            assert mate != a
            if a > mate:
                continue
            first = a or step
            count = 1+(alpha-1-first)//step
            assert 0 < count < modulus
            diff = 18*first+1
            z = base-psi(-2*first)
            root = even_root(z, 4*size)//2
            inv = pow(4*root+1, -1, modulus)
            slope = -diff*inv % modulus
            initial = root//h
            lifted = set()
            for k in range(count):
                actual = psi(-2*(first+step*k)) % (4*size)
                assert actual not in used
                used.add(actual)
                assert (actual-psi(-2*first)-h*diff*k) % (4*size) == 0
                lifted.update({-actual % (8*size), (-actual+4*size) % (8*size)})
            if a == 0:
                lifted.add(2*size)
                assert len(lifted) % 2
            stride = 5*h
            assert lifted != {(x+stride*n) % (8*size) for x in lifted}
            # At a whole period, geometric differencing alone gives no certificate.
            assert lifted == {(x+stride*2*modulus) % (8*size) for x in lifted}
            merged = Counter()
            for i in range(n):
                offset = initial+5*i*inv
                parity = (floor_sum(count, modulus, slope, offset+modulus//4)
                          -floor_sum(count, modulus, slope, offset-modulus//4)) % 2
                expected = 0
                for k in range(count):
                    y = base+stride*i-psi(-2*(first+step*k))
                    x = even_root(y, 4*size)//2
                    expected ^= min(x, 4*size-x) < size
                assert parity == expected
                for x in lifted:
                    merged[(x+stride*i) % (8*size)] ^= 1
                stats["row ranks"] += 1
            assert any(merged.values())
            stats["classes"] += 1
        assert used == {psi(-2*t) % (4*size) for t in range((alpha+1)//2, alpha)}
        stats["distinct"] += len(used)
    print("residual classes", dict(stats))


if __name__ == "__main__":
    endpoints()
    next_bit()
    close_graphs()
    shifted_slices()
    direct_dilation()
    pairing()
    shared_endpoints()
    residual_classes()

