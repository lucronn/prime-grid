"""The two cusps of the five-isogeny and the signed closed trace."""

from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmcycle import closed_walks, graph, target
from quadratic_line_radius_strip_singular_grid_cmdyadic import (
    delta, even, group, multiply, positions, ratios, square,
)


def change(word, powers):
    """Triangular change from t to D(t), which starts with t."""
    result = 0
    while word:
        bit = word & -word
        word ^= powers[bit.bit_length()-1]
        result ^= bit
    return result


def bridge(width, degree):
    bound = (degree+1)**2
    mask = (1 << (bound+1))-1
    d = delta(bound) ^ delta(bound, 5)
    powers = [1]
    for _ in range(bound):
        powers.append(multiply(d, powers[-1], mask))
    x = group(ratios(width, bound))
    y = [sum(1 << (5*i) for i in positions(f) if 5*i <= bound) for f in x]
    series = []
    for i in range(degree+1):
        value = y[i//2] if i % 2 == 0 else x[i//2+1] ^ y[i//2+1]
        series.append(change(value, powers))
    assert series[0] == 1
    doubled = [square(word, mask) for word in series]
    quotients = []
    for j, word in enumerate(series):
        for i in range(j):
            word ^= multiply(quotients[i], doubled[j-i], mask)
        assert word.bit_length()-1 <= (j+1)**2
        quotients.append(word)
    return quotients, series


def base_transfer(h, degree):
    bound = (degree+1)**2
    mask = (1 << (bound+1))-1
    x = delta(bound)
    powers = [1]
    for _ in range(bound):
        powers.append(multiply(x, powers[-1], mask))
    source = [change(f, powers) for f in group(ratios(h, bound))]
    doubled = [square(f, mask) for f in source]
    base = []
    for j, word in enumerate(source):
        if 2*j > degree:
            break
        for i in range(j):
            word ^= multiply(base[2*i], doubled[j-i], mask)
        base.extend([word, 0])
    return base[:degree+1]


def transfer_traces(multiplier, n):
    width = len(multiplier)
    size = max(f.bit_length()-1 for f in multiplier)
    # Odd sections never return to degrees at or above size.
    table = []
    for j in range(size):
        row = {}
        for b, f in enumerate(multiplier):
            for power in positions(f):
                if (power+j) % 2:
                    i = (power+j)//2
                    row[i] = row.get(i, 0) ^ (1 << b)
        table.append([(i, tuple(positions(bits))) for i, bits in row.items()])
    traces = [0]*(n+1)
    mask = (1 << width)-1
    for start in range(size):
        active = {start: 1}
        for length in range(1, n+1):
            following = {}
            for src, word in active.items():
                for i, shifts in table[src]:
                    for b in shifts:
                        if word << b & mask:
                            following[i] = following.get(i, 0) ^ (word << b & mask)
            active = {i: w for i, w in following.items() if w}
            traces[length] ^= active.get(start, 0)
    return traces


def to_z(word):
    result = 0
    for index in positions(word):
        b = index
        while True:
            result ^= 1 << b
            if not b:
                break
            b = (b-1) & index
    return result


def apply_odd(multiplier, vector):
    limit = max(f.bit_length() for f in multiplier)
    mask = (1 << (2*limit))-1
    result = [0]*len(vector)
    for i, f in enumerate(vector):
        if f:
            for j, g in enumerate(multiplier[:len(vector)-i]):
                result[i+j] ^= multiply(f, g, mask)
    return [even(word >> 1) for word in result]


def good(index):
    return all(len(run) % 3 != 2 for run in bin(index)[2:].split("0"))


def support_checks(quotients, series):
    for j, poly in enumerate(quotients):
        assert all(p.bit_count() <= j for p in positions(poly))
        equality = [p for p in positions(poly) if p.bit_count() == j]
        assert equality == {0: [0], 1: [1], 2: [3]}.get(j, [])
    hits = 0
    for m in range(1024):
        cost = next((j for j, coeff in enumerate(series) if coeff >> m & 1), len(series))
        assert cost >= m.bit_count()
        assert (cost == m.bit_count()) == good(m)
        hits += good(m)
    counts = [1, 2, 3]
    while counts[-1] <= 1 << 61:
        counts.append(sum(counts[-3:]))
    for i in range(13):
        assert sum(map(good, range(1 << i))) == counts[i]
    print("No extra leading cost, step at traffic threshold, adjacent counts",
          hits, len(counts)-1, counts[-2:])


def integer_word(k, modulus):
    """Use direct ordinary divisor counts for both discriminants at once."""
    full = 8*4**k
    log = {pow(5, j, modulus): j for j in range(modulus//4)}
    result = 0
    for scale in (1, 5):
        for y in range(1, isqrt((full-1)//scale)+1, 2):
            label = full-scale*y*y
            if label % 5 in (2, 3):
                half = sum(label % d == 0 for d in range(1, isqrt(label)+1, 2))
                if half % 2:
                    result ^= 1 << log[scale*y*y % modulus]
    return result


def comparison(h, n):
    degree = (2 << h)-1
    quotient, series = bridge(h+1, degree)
    base = base_transfer(h, degree)
    units = closed_walks(graph(h), 17)
    first = transfer_traces(quotient, n)
    second = transfer_traces(base, n)
    for j in range(1, n+1):
        assert to_z(units[j]) == first[j] ^ second[j]
    if h == 4:
        support_checks(quotient, series)
    modulus = 8 << h
    powers = {pow(5, i, modulus): i for i in range(degree+1)}
    vector = [1]+[0]*degree
    slots = odd = unadjusted = switched = 0
    for k in range(9):
        length = 2*k+1
        adjusted = 0
        for i in positions(units[length]):
            value = target(pow(5, i, modulus), length, modulus)
            adjusted ^= 1 << powers[value]
        predicted = sum((f & 1) << (i+1) for i, f in enumerate(vector[:-1]))
        assert to_z(adjusted) == predicted
        assert adjusted == integer_word(k, modulus)
        unadjusted += (adjusted ^ units[length]).bit_count()
        slots += degree+1
        odd += adjusted.bit_count()
        for i in range(0, degree+1, 2):
            switched += (adjusted >> i ^ adjusted >> (i+1)) & 1
        if k < 8:
            vector = apply_odd(quotient, apply_odd(quotient, vector))
    print("Depth, raw traces, both slots, odd, unadjusted misses, swapped pairs",
          h, n, slots, odd, unadjusted, switched)
    if h >= 2:
        assert switched and unadjusted


if __name__ == "__main__":
    for h in range(1, 5):
        comparison(h, 9 if h < 4 else 3)
