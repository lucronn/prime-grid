"""Theta ratios on a binary tower and exact finite Cartier certificates."""

from collections import Counter
from functools import cache
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmsection import mark, product, series_inputs


def positions(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length()-1
        bits ^= low


def multiply(left, right, mask):
    result = 0
    for i in positions(left):
        result ^= right << i
    return result & mask


def square(word, mask):
    return sum(1 << (2*i) for i in positions(word)) & mask


def even(word):
    return sum(1 << (i//2) for i in positions(word) if i % 2 == 0)


def delta(bound, scale=1):
    return sum(1 << (scale*i*i) for i in range(1, isqrt(bound//scale)+1, 2))


def nearest(w, modulus):
    w %= modulus
    return min(w, modulus-w)


def ratios(h, bound):
    modulus = 4 << h
    radius = isqrt(8*bound+1)
    inverse = product(1, 2*bound, bound)
    mask = (1 << (bound+1))-1
    result = dict.fromkeys(range(1, modulus, 4), 0)
    for y in range(-radius, radius+1):
        if y % 4 == 1:
            result[y % modulus] ^= (inverse << ((y*y-1)//8)) & mask
    return result


def tower_checks():
    bound = 1024
    mask = (1 << (bound+1))-1
    x = delta(bound)
    heights = (7, 9, 11)
    lambert = series_inputs(bound)[0]
    previous = {1: (1, x, 0)}
    for h in range(1, 7):
        modulus = 4 << h
        next_level = {}
        lookup = ratios(h, bound)
        stats = Counter()
        for w, actual in lookup.items():
            parent = w % (modulus//2)
            prev_ratio, u, old = previous[parent]
            s = int(nearest(w, modulus) == nearest(w, modulus//2))
            rhs = u ^ old
            while rhs:
                s ^= rhs
                rhs = square(rhs, mask)
            child = multiply(u, square(s, mask), mask)
            ratio = s
            for _ in range(h-1):
                ratio = square(ratio, mask)
            result = multiply(prev_ratio, ratio, mask)
            assert result == actual
            next_level[w] = result, child, u
            stats["ratios"] += 1
            if w < modulus//2:
                sibling = lookup[w+modulus//2]
                uncle = previous[parent ^ (modulus//4)][0] if h > 1 else 1
                target = multiply(result, sibling, mask)
                power = x
                for _ in range(2*h-2):
                    power = square(power, mask)
                assert target == multiply(power, square(uncle, mask), mask)
                stats["wrong uncle"] += target != multiply(power, square(prev_ratio, mask), mask)
                assert result ^ sibling == prev_ratio
                stats["products"] += 1
            first = next_level[w][0]
            odd = first ^ square(even(first), mask)
            root = next_level[w][0] if h == 1 else root_ratios[w % 8]
            assert odd == multiply(first, 1 ^ root, mask)
            weighted = multiply(first, lambert, mask)
            for n in heights:
                m = 1 << (n-1)
                radius = isqrt(8*m-1)
                expected = 0
                for y in range(w-((radius+w)//modulus)*modulus, radius+1, modulus):
                    expected ^= mark(8*m-y*y)
                    stats["slots"] += 1
                assert (weighted >> m & 1) == expected
                stats["parents"] += 1
                stats["ones"] += expected
        if h == 1:
            root_ratios = lookup
        previous = next_level
        print("Tower depth", h, dict(stats))


def group(lookup):
    width = len(lookup)
    result = [0]*width
    for a in range(width):
        word = lookup[pow(5, a, 4*width)]
        for i in range(a+1):
            if a & i == i:
                result[i] ^= word
    assert result[0] == 1
    return result


def certificate():
    bound = 300
    mask = (1 << (bound+1))-1
    x = delta(bound)
    powers = [1]
    for _ in range(bound):
        powers.append(multiply(x, powers[-1], mask))
    coords = []
    for word in group(ratios(4, bound)):
        result = 0
        while word:
            bit = word & -word
            word ^= powers[bit.bit_length()-1]
            result ^= bit
        coords.append(result)
    den = [square(value, mask) for value in coords]
    quotient = []
    for b, value in enumerate(coords):
        for j in range(b):
            value ^= multiply(quotient[j], den[b-j], mask)
        assert value.bit_length()-1 <= 4*b*b//3
        quotient.append(value)
    print("C powers through b=5", [list(positions(p)) for p in quotient[:6]])
    return quotient


def step(row, coeffs, weighted):
    """Apply U(C * row), either on X-powers or in the e_j basis."""
    result = [0]*len(row)
    for a, poly in enumerate(row):
        if not poly:
            continue
        for b, terms in enumerate(coeffs[:len(row)-a]):
            if weighted:
                current = poly
                for j in range(terms.bit_length()):
                    if terms >> j & 1:
                        result[a+b] ^= current
                    current = (current << 5) ^ (current << 6)
            else:
                for j in positions(terms):
                    result[a+b] ^= poly << j
    return [even(poly) for poly in result]


def weighted_terms(row):
    return sorted((b+1-i.bit_length(), b, i)
                  for b, poly in enumerate(row) for i in positions(poly))


def section_checks(coeffs):
    row = [1]+[0]*15
    row = step(row, coeffs, False)
    row[0] ^= 1
    for _ in range(4):
        row = step(row, coeffs, False)
    terms = weighted_terms(row)
    print("Order certificate", terms[:6])
    assert terms[0] == (7, 7, 1) and terms[1][0] >= 8

    bound = 1 << 14
    x = delta(bound)
    y = delta(bound, 5)
    mask = (1 << (bound+1))-1
    for h in range(1, 5):
        width = 1 << h
        direct = group(ratios(h, bound))
        data = [[f >> (1 << n) & 1 for f in direct] for n in range(15)]
        dy = [multiply(x ^ y, f, mask) for f in direct]
        extra = [[g >> (1 << n) & 1 for g in dy] for n in range(15)]
        initial = [1]+[0]*(width-1)
        xr = [2]+[0]*(width-1)
        dr = xr[:]
        end = 2*width-2-h%2
        terminal = [0]*(width-1)+[1 << (1 if h % 2 == 0 else 3)]
        limit = (0, 0, 3, 5, 13)[h]
        stats = Counter()
        for n in range(end+2):
            later = step(initial, coeffs, False)
            if n < len(data):
                pred = [(v >> 1 & 1) ^ (direct[b] >> 1 & 1)
                        for b, v in enumerate(initial)]
                assert pred == data[n]
                assert [v.bit_count() % 2 for v in dr] == extra[n]
                stats["scalar checks"] += 2*width
            assert (initial == later) == (n >= limit)
            if h >= 3 and n == limit-1:
                assert [left ^ right for left, right in zip(initial, later)] == [0]*(width-1)+[2]
            if n == end:
                assert dr == terminal and (h == 1 or not any(xr))
            assert bool(any(dr)) == (n <= end)
            if n == width-1:
                assert xr == [0]*(width-1)+[2]
            if n >= width:
                assert not any(xr)
            stats["sections"] += 1
            initial = later
            dr = step(dr, coeffs, True)
            xr = step(xr, coeffs, False)
        print("Section depth, stable, last D", h, limit, end, dict(stats))


def offset(k):
    return {1: 1, 4: 3, 7: 1, 10: 2}.get(k % 12, 0)


def excess_certificate(coeffs):
    """Propagate (excess, index) states, keeping the first nine normalized bits."""
    @cache
    def edges(j):
        pairs = set()
        for b, terms in enumerate(coeffs):
            for power in positions(terms):
                subset = power
                while True:
                    raw = j+5*power+subset
                    if raw % 2 == 0:
                        target = raw//2
                        gain = 2*b+j.bit_length()-target.bit_length()-1
                        assert gain >= 0
                        if gain <= 16:
                            pairs.symmetric_difference_update([(gain, target)])
                    if not subset:
                        break
                    subset = (subset-1) & power
        return sorted(pairs)

    def advance(states, limit):
        later = set()
        for excess, j in states:
            for gain, target in edges(j):
                if gain+excess > limit:
                    break
                later.symmetric_difference_update([(gain+excess, target)])
        return later

    # Check the induced leading map of T^24 (1 + T^6) to excess two.
    for seed, predicted in enumerate(({1, 4}, {3}, {2, 3}, {1}), 1):
        states = {(0, seed)}
        for _ in range(24):
            states = advance(states, 2)
        earlier = states
        for _ in range(6):
            states = advance(states, 2)
        assert earlier ^ states == {(2, j) for j in predicted}

    states = {(0, 1)}
    history = []
    for n in range(105):
        if n == 3:
            saved = {(d, j) for d, j in states if d <= 6}
        if n == 27:
            assert saved == {(d, j) for d, j in states if d <= 6}
            print("Excess cycle at 3 and 27", len(saved))
        if n % 2 == 0:
            history.append(states)
        states = advance(states, 16)

    for e in range(9):
        period = 3 << e.bit_length()
        words = []
        restricted = []
        for states in history:
            current = {(d, j) for d, j in states if d <= 2*e}
            restricted.append(current)
            word = 0
            for d, j in current:
                weight = d+j.bit_length()-1
                assert weight % 2 == 0
                word ^= 1 << (weight//2)
            words.append(word & ((2 << e)-1))
            if e >= 3:
                assert (word & -word).bit_length()-1 == offset(len(words)-1)
        start = next(i for i in range(len(words)-period)
                     if restricted[i] == restricted[i+period])
        block = words[start:start+period]
        for step in range(1, period):
            if period % step == 0:
                assert block[step:]+block[:step] != block
        print("Highest offset, first repeated state, least bit period", e, start, period)


def direct_five():
    width = 16
    addresses = {pow(5, i, 4*width): i for i in range(width)}
    columns = [sum(1 << j for j in range(i+1) if j & i == j) for i in range(width)]
    stats = Counter()
    for k in range(1, 11):
        total = 1 << (2*k+3)
        radius = isqrt(total-1)
        word = 0
        for x in range(-radius, radius+1):
            if x % 4 != 1:
                continue
            label = total-x*x
            assert label % 5
            stats["visits"] += 1
            if label % 5 in (2, 3) and mark(label):
                stats["marks"] += 1
                word ^= columns[addresses[x % (4*width)]]
        degree = (word & -word).bit_length()-1
        assert degree == k+offset(k)
        stats["failed linear guess"] += degree != k
    print("Direct five-witness orders", dict(stats))


if __name__ == "__main__":
    tower_checks()
    coeffs = certificate()
    section_checks(coeffs)
    excess_certificate(coeffs)
    direct_five()
