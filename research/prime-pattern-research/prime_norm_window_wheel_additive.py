"""Finite certificates and small controls for prime-field interval masks."""

from fractions import Fraction as F
from itertools import combinations
from math import comb, gcd, isqrt


WIDTH = 24
Q = 2**WIDTH - 3
LOW = F(13404079617, 10**17) * F(999999, 10**6)
HIGH = F(13404080092, 10**17) * F(1000001, 10**6)


def partitions(total, limit):
    if not total:
        yield ()
        return
    for size in range(1, min(total, limit) + 1):
        for tail in partitions(total - size, size):
            yield (size,) + tail


def profile(bins, occupancies):
    choose = bins // 4
    vacant = bins - len(occupancies)
    counts = [0] * (sum(occupancies) + 1)
    for take in range(min(len(occupancies), choose) + 1):
        for chosen in combinations(occupancies, take):
            counts[sum(chosen)] += comb(vacant, choose - take)
    all_masks = comb(bins, choose)
    assert sum(counts) == all_masks
    return (sum(comb(c, 2) for c in occupancies),
            F(counts[1], all_masks), F(sum(counts[::2]), all_masks))


def credit(single, even):
    return single * (1 + even + even * even)


def minimum(bins, k, q=Q, width=WIDTH):
    length = 2**width // bins
    tail = length - (2**width - q)
    collision = F((bins - 1) * comb(length, 2) + comb(tail, 2), comb(q, 2))
    mean = comb(k, 2) * collision
    laws = [profile(bins, partition) for partition in partitions(k, k)
            if len(partition) <= bins]
    trials = [(credit(s, e), s, e) for d, s, e in laws if d == mean]
    for d, s, e in laws:
        for other, t, f in laws:
            if d < mean < other:
                weight = (other - mean) / (other - d)
                one = s * weight + t * (1 - weight)
                even = e * weight + f * (1 - weight)
                trials.append((credit(one, even), one, even))
    return min(trials)


def envelope(bins, q=Q):
    floor = [minimum(bins, k)[0] / k for k in range(1, 7)] + [F(0)]
    vertices = []
    for i, j in combinations(range(len(floor)), 2):
        b = (floor[i] - floor[j]) / (j - i)
        a = floor[i] + i * b
        if b < 0 or any(a - t * b > v for t, v in enumerate(floor)):
            continue
        gross = a * q * LOW - b * q * (q - 1) * HIGH**2
        loss = F(2002, 10**6) + q * F(13404080092, 10**17) / 2**23
        loss += sum(F(1, 2**k) for k in (59, 80, 259))
        vertices.append((gross - loss, a, b))
    return max(vertices), floor


def price():
    assert all(Q % d for d in range(2, isqrt(Q) + 1))
    for bits in range(2, 9):
        bins = 2**bits
        (net, a, b), floor = envelope(bins)
        print("bins, net, a, b", bins, float(net), float(a), float(b))
        print("floors", [round(float(v) * (j + 1), 8) for j, v in enumerate(floor)])
    a, b = F(239, 512), F(55, 512)
    for k in range(1, 7):
        assert minimum(4, k)[0] >= k * (a - b * (k - 1))
    assert a < 5 * b
    gross = a * Q * LOW - b * Q * (Q - 1) * HIGH**2
    loss = F(2002, 10**6) + Q * F(13404080092, 10**17) / 2**23
    loss += sum(F(1, 2**k) for k in (59, 80, 259))
    net = gross - loss - 15 * HIGH / 4
    assert net > F(50448, 100000)
    population = (Q * (Q - 1))**3
    assert population.bit_length() == 144
    assert F(2**230 % population, 2**230) < F(1, 2**86)
    print("simple minorant, endpoint loss, final net",
          float(gross), float(15 * HIGH / 4), float(net))


def multiply(x, y, bits):
    result = 0
    while y:
        if y & 1:
            result ^= x
        x <<= 1
        if x >= 1 << bits:
            x ^= (1 << bits) + 3
        y >>= 1
    return result


def code(exponent, bits):
    exponent %= 2**bits - 1
    base, value = 2, 1
    while exponent:
        if exponent & 1:
            value = multiply(value, base, bits)
        base = multiply(base, base, bits)
        exponent >>= 1
    return value


def orbit_checks():
    order = 2**22 - 1
    assert order == 3 * 23 * 89 * 683 and Q == 4 * order + 1
    # Use an unreduced exponent for the order check.
    def power(exponent):
        value = 1
        for bit in bin(exponent)[2:]:
            value = multiply(value, value, 22)
            if bit == "1":
                value = multiply(value, 2, 22)
        return value
    checks = [power(order // d) for d in (1, 3, 23, 89, 683)]
    assert checks[0] == 1 and 1 not in checks[1:]
    print("orbit checks", checks)
    for x in (0, 1, order - 1, order, Q - 2, Q - 1):
        for y in (0, 1, order - 1, order, Q - 2, Q - 1):
            target = (x - y) % Q
            assert code(target, 22) == multiply(code(x + int(y > x), 22), code(-y, 22), 22)


def bucket_checks():
    q, length = 13, 4
    changed = laws = 0
    for k in range(1, 7):
        for marks in (tuple(range(k)), tuple(range(0, 2 * k, 2)), tuple(range(q - k, q))):
            counts = [0] * (k + 1)
            collisions = 0
            for a in range(1, q):
                for b in range(q):
                    entries = [(a * i + b) % q for i in marks]
                    bins = [sum(phase // length == j for phase in entries) for j in range(4)]
                    collisions += sum(comb(size, 2) for size in bins)
                    for j, size in enumerate(bins):
                        counts[size] += 1
                        changed += sum((phase // length == j) != ((phase - j * length) % q < length - 1)
                                       for phase in entries)
            assert F(collisions, q * (q - 1)) == F(comb(k, 2) * 18, comb(q, 2))
            one, even = F(counts[1], sum(counts)), F(sum(counts[::2]), sum(counts))
            assert credit(one, even) >= minimum(4, k, q, 4)[0]
            laws += 1
    assert changed == 3 * sum(range(1, 7)) * (q - 1) * 5
    print("bucket laws, endpoint changes", laws, changed)


def pieces(upper, size, modulus):
    lower = upper + 1 - size
    yield max(0, lower), upper, 0
    if lower < 0:
        yield lower + modulus, modulus - 1, 1


def direct(marks, masks, q):
    parities = [0] * 3
    words = [0] * 3
    for i, count in enumerate(marks):
        for j, (a, b) in enumerate(masks):
            t = (a * i + b) % q
            if t < 3 and count % 2:
                parities[j] ^= 1
                words[j] ^= code(t, 2)
    return parities, words


def mini_sweep(unaligned=False):
    q, base, step = 13, 12, 10
    stats = [0] * 8
    periods = (17 * 19,) if unaligned else (13 * 17, 13**2 * 17)
    for period in periods:
        end = base + step * period
        bound = isqrt(end) + 1
        xs = [2 * x * x + x for x in range(-bound, bound + 1)]
        zs = [9 * z * z - 2 * z for z in range(-bound, bound + 1)]
        all_sums = [0] * end
        for f in xs:
            for g in zs:
                if base <= f + g < end:
                    all_sums[f + g] += 1
        for v in (0, 1, 8, 23, 97, period - 1):
            for w in (0, 1, 2, 5, 13, 17, 26, 169, period - 1):
                divisor = gcd(w, period)
                reduced = period // divisor
                if reduced == 1 or (not unaligned and reduced % q):
                    stats[0] += 1
                    continue
                low = step * divisor
                inverse = pow(w // divisor, -1, reduced)
                masks = [(1 + (w + 3 * j) % 12, (v + j * w) % q) for j in range(3)]
                marks = [all_sums[base + step * ((v + i * w) % period)] for i in range(q)]
                parities, words, faulty = [0] * 3, [0] * 3, [0] * 3
                vertical = {}
                for g in zs:
                    quot, remainder = divmod(-g, low)
                    y = inverse * quot % reduced
                    vertical.setdefault(remainder, []).append((g, y))
                for f in xs:
                    quot, remainder = divmod(f - base - step * v, low)
                    s = inverse * quot % reduced
                    active = [(g, y) for g, y in vertical.get(remainder, [])
                              if base <= f + g < end]
                    if not active:
                        continue
                    for j, (a, b) in enumerate(masks):
                        for lo, hi, rank_wrap in pieces(s, q, reduced):
                            sigma = (a * (s + rank_wrap * reduced) + b) % q
                            for left, right, phase_wrap in pieces(sigma, 3, q):
                                stats[7] += 1
                                total = weighted = 0
                                for g, y in active:
                                    eta = a * y % q
                                    if lo <= y <= hi and left <= eta <= right:
                                        total ^= 1
                                        weighted ^= code(-eta, 2)
                                        stats[1] += 1
                                        stats[2] += rank_wrap
                                        stats[3] += phase_wrap
                                parities[j] ^= total
                                words[j] ^= multiply(code(sigma + phase_wrap, 2), weighted, 2)
                                faulty[j] ^= multiply(code(sigma, 2), weighted, 2)
                assert (parities, words) == direct(marks, masks, q)
                chosen = 0 if parities[0] else 1 if parities[1] else 2
                a, b = masks[chosen]
                hits = [i for i, count in enumerate(marks) if count % 2 and (a * i + b) % q < 3]
                if len(hits) == 1:
                    decoded = next(t for t in range(3) if code(t, 2) == words[chosen])
                    assert (decoded - b) * pow(a, -1, q) % q == hits[0]
                    stats[4] += 1
                stats[5] += int(words != faulty)
                stats[6] += 1
    assert min(stats) > 0
    print("unaligned, skipped, selected, rank wraps, phase wraps, singletons, carry errors, draws, boxes",
          unaligned, stats)


if __name__ == "__main__":
    price()
    orbit_checks()
    bucket_checks()
    mini_sweep()
    mini_sweep(unaligned=True)
