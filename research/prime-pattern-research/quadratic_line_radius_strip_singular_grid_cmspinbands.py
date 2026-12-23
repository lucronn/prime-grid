"""Exact free-window counts and fixed-mask controls in signed spin coordinates."""

from collections import Counter
from fractions import Fraction
from itertools import product

from quadratic_line_radius_strip_singular_grid_cmspinprefix import signed_output


def words(length):
    return product((0, 1), repeat=length)


def window(m, extra, before, after, stats):
    side = m+extra
    q = 1 << m
    logs = {pow(5, j, 8*q): j for j in range(2*q)}
    reference = (0,)*side
    free = tuple(words(side))
    mass = [0, 0]
    total = Counter()
    for mid in words(m-1):
        def read(a, b):
            return logs[signed_output(before+a+mid+b+after) % (8*q)]

        first = [read(a, reference) for a in free]
        second = [read(reference, b) for b in free]
        for j, values in enumerate((first, second)):
            histogram = Counter(x % q for x in values)
            mass[j] += sum(v*v for v in histogram.values())
        if extra == 0:
            for i, a in enumerate(free):
                for j, b in enumerate(free):
                    actual = read(a, b)
                    error = (actual-first[i]-second[j]+first[0]) % (2*q)
                    assert error % q == 0
                    stats["one higher fails"] += bool(error)
                    total[actual % q] += 1
                    stats["direct folds"] += 1
        if not after:
            # Changing only the very last sign has zero effect on the first digit.
            assert (second[0]-second[1]) % 2 == 0
            stats["terminal exceptions"] += 1
    variance = (1 << side)*((1 << (m-1))-1)
    mean = 1 << (2*side-1)
    assert mass == [variance+mean]*2
    stats["masses"] += 2
    if extra == 0:
        assert all(abs(total[y]-mean) <= variance and total[y] > 0 for y in range(q))
        stats["targets"] += q
    else:
        assert 16*variance < mean


def local_support():
    checked = 0
    minimum = 16
    for coeffs in product((1, 3), repeat=4):
        values = []
        for bits in words(4):
            linear = sum(x*y for x, y in zip(coeffs, bits))
            near = sum(x*y for x, y in zip(bits, bits[1:]))
            far = sum(x*y for x, y in zip(bits, bits[2:]))
            values.append((linear+2*near+4*far) % 8)
        for mask in range(1, 16):
            for slope in (0, 2, 4, 6):
                residual = Counter((values[w ^ mask]-(1+slope)*values[w]) % 8
                                   for w in range(16))
                weight = 16-max(residual.values())
                assert weight >= 4
                minimum = min(minimum, weight)
                checked += 1
    print("Local cases and minimum weight", checked, minimum)


def placements(r, m, offset):
    stride = 4*m+6
    length = 3*m+7
    starts = [j*stride for j in range(offset//stride)]
    right = r-offset-4
    starts.extend(r-length-j*stride for j in range(right//stride))
    assert len(starts) >= 3
    windows = sorted([(t, t+length) for t in starts[:3]]+[(offset, offset+4)])
    assert windows[0][0] >= 0 and windows[-1][1] <= r
    assert all(left[1]+m-1 <= right[0] for left, right in zip(windows, windows[1:]))
    return starts[:3]


def compensate(m, offset, stats):
    r = 16*m+28
    starts = placements(r, m, offset)
    q = 1 << m
    width = 3*m+7
    bits = [0]*r+[1, 0]
    mask = [int(i == offset or (i < r and i % 5 == 3)) for i in range(r+2)]
    logs = {pow(5, j, 32): j for j in range(8)}

    def read():
        y = logs[signed_output(bits) % 32]
        changed = logs[signed_output([x ^ d for x, d in zip(bits, mask)]) % 32]
        return y % q, (changed-y) % 8

    zero, base = read()
    representatives = []
    for start in starts:
        options = {}
        for word in words(width):
            bits[start:start+width] = word
            y, f = read()
            options.setdefault((y-zero) % q, (word, (f-base) % 8))
            if len(options) == q:
                break
        assert len(options) == q
        bits[start:start+width] = [0]*width
        representatives.append(options)

    answers = Counter()
    for test in words(4):
        bits[offset:offset+4] = test
        y, f = read()
        for a, b in product(range(q), repeat=2):
            c = (-y-a-b) % q
            expected = f
            for i, value in enumerate((a, b, c)):
                word, change = representatives[i][value]
                bits[starts[i]:starts[i]+width] = word
                expected += change
            z, response = read()
            assert z == 0 and response == expected % 8
            answers[response] += 1
            stats["compensated"] += 1
        for start in starts:
            bits[start:start+width] = [0]*width
    assert 9*max(answers.values()) <= 7*sum(answers.values())


def price():
    count = 0
    for m in range(2, 13):
        r = 16*m+28
        for offset in range(r-3):
            placements(r, m, offset)
            count += 1
    limit = (166490646-128-28)//16
    floor = Fraction(15, 16)**3*Fraction(2, 9)/(1+Fraction(1, 16)**3)
    assert floor == Fraction(750, 4097) and 6*floor > 1
    print("Placements, maximum digits, conditioned error floor", count, limit, floor)
    print("Completion and 1/16 accuracy up to", (166490646-128+1)//3,
          (166490646-128-7)//3)
    for size in (4, 8, 16):
        for a, b, c in product(range(size//2), repeat=3):
            # Minority counts for the three derivative distributions.
            if a+b+c >= size:
                agreement = sum((size-i)*(size-j)+i*j for i, j in ((a, b), (a, c), (b, c)))
                assert 3*agreement <= 5*size*size


if __name__ == "__main__":
    for sizes in ((2, 3), (4,)):
        stats = Counter()
        for m in sizes:
            for before in ((), (1, 0)):
                for after in ((0,), (1,), (1, 0), (0, 1, 1)):
                    window(m, 0, before, after, stats)
                window(m, 4, before, (1,), stats)
            window(m, 0, (), (), stats)
            if m <= 3:
                for offset in (0, 8*m+12, 16*m+24):
                    compensate(m, offset, stats)
        print("m", sizes, dict(stats))
    local_support()
    price()
