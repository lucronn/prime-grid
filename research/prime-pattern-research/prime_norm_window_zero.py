"""Exact small controls and one-sided bounds for recovering row zero."""

from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction
from itertools import combinations, product
from math import comb
from random import Random

from prime_norm_window_strips import HEIGHT, LEVEL, LN2, R, YEAR, selection

getcontext().prec = 60
RATE = 1 / (D(".03240017066179") * HEIGHT * LN2)
EPS = D("1e-6")
FALSE = D(2) ** -23
PAIR = D("12.052")
CORE = D(HEIGHT) ** 2 / (2 * R * LEVEL)
TAIL = D(HEIGHT) / (40 * (2**40 - 1))
LOG_GAP = (D("1.782") * (40 * LN2 + D(".5") / (40 * LN2))
           * D(".03240017180909")).ln()
SLOPES = (0, 1, 2, 3, D("2.5"), 3, D("3.5"))


def submasks(mask):
    subset = mask
    while subset:
        yield subset
        subset = (subset - 1) & mask
    yield 0


def xor_sum(terms):
    result = 0
    for term in terms:
        result ^= term
    return result


def pascal(size):
    """Bit-packed Pascal rows by addition, independent of the submask formula."""
    row = 1
    for _ in range(size):
        yield row
        row ^= row << 1


def prefix_word(r, a, n, translate):
    if r >= n * a:
        return 0
    even = r % (2 * a) < a
    low = a <= r % (4 * a) < 3 * a
    high = sum(1 << bit for bit in range(1, n.bit_length() - 1)
               if r & (a << bit))
    return (1 | ((high | low | (translate * n)) << 1)) if even else 2 * low


def centered_and_prefix():
    n, period = 8, 1024
    stats = Counter()
    rows = list(pascal(4 * period))
    for odd, a in product((3, 5, 7), (8, 16)):
        inverse = pow(odd, -1, 4 * period)
        start = 4 * period + 5
        order = period - (n - 1) * a - 1
        bits = [a, 2 * a, 4 * a, period, 2 * period]
        stride = odd * a
        assert n * stride + 5 < period
        for delta in range(4 * period):
            translate, residual = divmod(delta, period)
            rank, offset = divmod(residual, stride)
            hit = rank < n and offset == 0
            expected = (1 | (rank + n * translate) << 1) if hit else 0
            r = inverse * delta % (4 * period)
            band = (start + delta) // period % 4
            right = prefix_word(r % period, a, n, band)
            left = prefix_word((r - 1) % period, a, n, band)
            wrong = prefix_word((r + 1) % period, a, n, band)
            assert right ^ left == expected
            stats["wrong shift"] += right ^ wrong != expected
            stats["missing copy"] += right != expected
            row = rows[4 * period - 1 - r]
            assert row >> order & 1 == hit
            tag = sum(((row >> (order + bit)) & 1) << j for j, bit in enumerate(bits))
            if hit:
                raw = tag ^ (4 * n - 1)
                decoded = raw % n + n * (odd * (raw // n) % 4)
                assert decoded == rank + n * translate
                stats["zero code"] += tag == 0
                stats["raw error"] += tag != decoded
                stats["hits"] += 1
            else:
                assert tag == 0
            for mask in range(a):
                target = rank < n and offset % odd == 0 and (offset // odd) & ~mask == 0
                assert row >> (order - mask) & 1 == target
                stats["submask bits"] += 1
            stats["sites"] += 1
    assert all(stats.values())
    print("cyclic", dict(stats))


def displaced_probes():
    # The entries are single-rank XORs after all four translates and groups.
    rng = Random(26319)
    stats = Counter()
    for s, n in product(range(1, 9), (5, 8, 15)):
        width = 1 << s
        powers = (1, 2, 3)  # 1, lambda, 1+lambda
        for _ in range(12):
            entries = [rng.getrandbits(1) for _ in range((n + 1) * width)]
            window = [sum(entries[h:h + n * width:width]) % 2 for h in range(width + 1)]
            assert window[0] ^ window[width] == entries[0] ^ entries[n * width]
            first = xor_sum(powers[h % 3] * window[h] for h in range(width))
            second = xor_sum(powers[(h + 1) % 3] * window[h + 1] for h in range(width))
            end = first ^ second
            assert end == window[0] ^ (powers[width % 3] * window[width])
            recovered = (end & 1) ^ ((end >> 1) if width % 3 == 2 else 0)
            assert recovered == window[0]
            stats["unprojected"] += end & 1 != window[0]
            stats["missing wrap"] += window[0] != window[width]
            stats["streams"] += 1
    assert all(stats.values())
    print("shifted sums", dict(stats))


def endpoint_sets(mask, n):
    step = mask & -mask
    starts = list(submasks(mask - step))
    return [b + i + end for b in starts for i in range(step) for end in (0, n)]


def grouped_orders():
    rng = Random(26320)
    stats = Counter()
    for word in range(64):
        assert set(submasks(word)) == {i for i in range(64) if i & ~word == 0}
    a, period = 4, 1024
    pascal_rows = list(pascal(period))
    for n in (7, 8):
        for _ in range(64):
            origin = rng.randrange(64)
            sites = [rng.randrange(period) for _ in range(19)]
            poly = xor_sum(pascal_rows[(e - origin * a + i * a) % period]
                           for e in sites for i in range(n))
            raw = xor_sum(pascal_rows[e] for e in sites)
            direct = xor_sum(int((e + i * a) % period == period - 1)
                             for e in sites for i in range(n))
            short = raw >> (period - 1 - (n - 1) * a) & 1
            if n == 8:
                assert short == direct
            else:
                stats["short error"] += short != direct

            def at(rank):
                return xor_sum(int((e + (rank - origin) * a) % period == period - 1)
                               for e in sites)

            answer = 0
            for mask in submasks(origin):
                bit = poly >> (period - 1 - mask * a) & 1
                answer ^= bit
                if mask:
                    ends = endpoint_sets(mask, n)
                    assert bit == xor_sum(at(i) for i in ends)
                    if (mask & -mask) <= 4 and not mask & 8:
                        assert len(set(ends)) == len(ends)
                        stats["disjoint"] += 1
                    else:
                        stats["overlap"] += len(set(ends)) < len(ends)
                    stats["wrong endpoint"] += bit != xor_sum(at(i) for i in endpoint_sets(mask, n+1))
                stats["orders"] += 1
            assert answer == direct
    assert all(stats.values())
    print("grouping", dict(stats))


def edge_bounds():
    # Each inequality uses integer arithmetic. Scale means by 10^16 and
    # coefficients by 10^5 times the collision denominator.
    unit = 10**16
    low, high = 1340408009, 1340408010
    assert low < RATE * unit < high
    assert CORE * (1 + D("1.3") * TAIL) + D(2)**-200 < D("12.05153")
    assert CORE * D("1.3") * LOG_GAP < D("7.382")
    assert D("12.05153") + D("7.382") / 32767 < PAIR
    assert FALSE < D(".00000012")
    # The wrap probability for any chosen displacement is below 10^-16.
    for n in (32767, 32768):
        for conditioned, count, scale in ((False, 65536, 38690), (True, 32767, 30500),
                                          (True, 8192, 30500)):
            sparse = count == 8192
            worst = (unit, 0, 0)
            for k in range(1, count + 1):
                center = 2 * scale // (2 * k + int(conditioned))
                best = (-unit, 0)
                for step in (max(1, min(n, center)), max(1, min(n, center + 1))):
                    denom = 2 * step if sparse else max(k, 2 * step)
                    slots = 8 * step * k
                    physical = 4 * (n + step) if conditioned else 0
                    x, y = slots * high, physical * high
                    charge = ((1205153 * denom + 738200) * x * x
                              + 1205200 * denom * x * y)
                    value = (slots * low * 99999900 - 12 * (x + y)) // 10**8
                    value -= charge // (unit * 100000 * denom) + 2
                    best = max(best, (value, step))
                if conditioned and k <= 3:
                    mu = 4 * n * RATE
                    one = k * mu * (1 - EPS) - PAIR * k * (k + 1) * mu**2 - FALSE * (k + 1) * mu
                    zero = 1 - (k + 1) * mu * (1 + EPS + FALSE)
                    best = max(best, (int(2 * min(one, zero) * unit), 0))
                worst = min(worst, (best[0], k, best[1]))
                if k == 32768:
                    assert worst[0] > 1840 * (unit // 100000)
                    print("15-bit unconditional", n, worst)
            target = 11456 if conditioned else 10700
            assert worst[0] > target * (unit // 10**6)
            print("edge minimum x 10^16, k, shift", n, conditioned, count, worst)


def proper_periods():
    for bits in range(1, 17):
        width = 1 << bits
        step = max(1, 32768 // width)
        assert step <= 32767
        length = step * width
        assert D("12.05153") + D("7.382") / length < PAIR
        x = 8 * length * RATE
        lower = (x / width) * (1 - EPS - PAIR * x) - FALSE * x - D(2)**-100
        hit = D(".0201" if bits <= 15 else ".0101") / width
        assert lower > hit
        risk = 24 * 23 * hit**2 * (1 - 2 * hit)**22 / 2
        if bits in (6, 15, 16):
            print("proper period bits, one-hot x width, risk", bits, float(lower * width), float(risk))


def rank_floor(q, steps, planes):
    size = len(SLOPES) if planes else 8
    floor = [D(1)] + [D(0)] * (size - 1)
    ratios = [D(100)] * size
    for _ in range(steps):
        previous = floor[:]
        for c in range(1, size):
            gain = previous[c - 1] - previous[c]
            assert gain >= 0
            if planes and c >= 2:
                double = previous[c - 2] - previous[c]
                factor = 4 if c == 3 else 2 * SLOPES[c]
                assert double >= factor * gain
                if gain:
                    ratios[c] = min(ratios[c], double / gain)
            slope = SLOPES[c] if planes else 2 * (1 - D(2)**-c) * (1 - q / 2)
            floor[c] += q * slope * gain
    if planes:
        print("plane ratio minima", [float(v) for v in ratios[2:]])
    return floor


def small_laws():
    stats = Counter()
    for c in range(1, 7):
        points = range(1, 1 << c)
        # Check every possible one-circuit model up to relabeling a basis.
        for length in [0] + list(range(5, c + 2)):
            support = [1 << j for j in range(c)]
            if length:
                support.append((1 << (length - 1)) - 1)
            pairs = [a ^ b for a, b in combinations([0] + support, 2)]
            assert len(set(pairs)) == len(pairs)
            weights = [1 if i < length - 1 or i == c else 2 for i in range(len(support))]
            least = min(sum(w for w, x in zip(weights, support) if (x & u).bit_count() % 2)
                        for u in points)
            assert sum(weights) >= SLOPES[c] * least
            stats["circuits"] += 1
        if c == 6:
            # The three nonzero check-column types have sizes 3, 3 and 2.
            # Solve two length-five relations sharing the last two positions.
            support = [1, 2, 4, 8, 16, 1 ^ 2 ^ 4 ^ 8 ^ 16, 32, 1 ^ 2 ^ 4 ^ 32]
            pairs = [a ^ b for a, b in combinations([0] + support, 2)]
            assert len(set(pairs)) == len(pairs)
            assert min(sum((x & u).bit_count() % 2 for x in support) for u in points) == 2
            stats["two relations"] += 1
        for trial in range(6):
            # Integer mass and exact XOR convolution on the projected space.
            rng = Random(100 * c + trial)
            law = [rng.randrange(1, 8) for _ in points]
            law.insert(0, 4096 - sum(law))
            mass = [1] + [0] * len(points)
            minority = min(sum(law[x] for x in points if (x & u).bit_count() % 2)
                           for u in points)
            # Use only the tested bias range.
            q = min(Fraction(2 * minority, sum(law)), Fraction(".011638"))
            floor = [1] + [0] * c
            for step in range(1, 24):
                mass = [sum(law[x] * mass[x ^ y] for x in range(len(law)))
                        for y in range(len(law))]
                floor = [1] + [floor[j] + q * Fraction(SLOPES[j]) * (floor[j-1] - floor[j])
                               for j in range(1, c + 1)]
                assert (1 << c) * min(mass) >= floor[c] * sum(mass), (c, trial, step)
                stats["convolutions"] += 1
    print("projected laws", dict(stats))


def schedule():
    for q in (D(".01840"), D(".01070")):
        lower = rank_floor(q, 24, False)
        print("ordinary errors d=3..6", q, [float(x / 2) for x in lower[4:]])
    q = D(".011638")
    rank = rank_floor(q, 23, True)
    print("conditional rank floor", [float(x) for x in rank])
    for n in (32767, 32768):
        mu = 4 * n * RATE
        alias = RATE * (1 + EPS)
        t = mu * (1 - EPS - FALSE) - PAIR * mu**2 - alias
        low = 1 - mu * (1 + EPS + FALSE)
        high = 1 - mu * (1 - EPS) + PAIR * mu**2 / 2
        assert D(".011456") / high > q
        loss = mu * (1 + EPS + 2 * FALSE) + alias
        cross = 1 - (t + loss) / 2
        assert low < cross < 1
        weight = 24 * min(low**55 * (2 * (1 - low) - loss), cross**55 * t)
        net, _ = selection(mu, PAIR, 56, 6, FALSE)
        miss = weight * rank[5]
        assert miss > net - D(".5")
        assert weight * rank[6] < net - D(".5")
        print("n, empty upper, weight, miss d=4..6, slack", n, float(high),
              float(weight), [float(weight * x) for x in rank[4:]], float(net - D(".5")))
    print("seconds per count", 19018314 / 144, "year bits", int(YEAR * 320000000000 * 8))


def expansion():
    d = 8192
    assert 3584 <= 8187 // 2
    tail = (-D(2) * (D(8187) / 2 - 3584)**2 / 8187).exp()
    assert tail < D(2)**-90
    assert 256**10 == 2**80
    # Condition on d bits of the y word, maintaining the same total error.
    z = LEVEL - d // 2
    assert R + 32 + 3456 + 2 * z - (221229712 - d) <= -512
    assert 110730965 + 5 + 2 * 116055 + d + 3200 + 2 * z < R
    small = D(d + 2) / (25 * (2**25 - 1))
    log_mean = small + D(".75") * (LOG_GAP / 16 + comb(16, 2) * small + TAIL)
    coefficient = D(HEIGHT)**2 / ((2 * R - 1) * z) * (1 + D("1.3") * log_mean) + D(2)**-200
    assert coefficient < D("12.5")
    def difference(ranks):
        mu = 4 * ranks * RATE
        return mu * (1 - EPS - FALSE) - D("12.5") * mu**2
    q = min(difference(k) for k in (49152, 65536))
    assert q > D(".01767")
    correlation = 1 - 2 * q
    good = D(15) / 16 - tail
    shared = good * (1 - (correlation**24 + D(2)**-80) / (1 - D(2)**-12)**2)
    individual = (correlation + D(2)**-79) / (1 - D(2)**-11)**2
    separate = good * (1 - D(46) / 4096) * (1 - individual**24)
    assert min(shared, separate) > D(".50")
    print("template, q, shared, separate", float(coefficient), float(q), float(shared), float(separate))


if __name__ == "__main__":
    centered_and_prefix()
    displaced_probes()
    grouped_orders()
    edge_bounds()
    proper_periods()
    small_laws()
    schedule()
    expansion()
