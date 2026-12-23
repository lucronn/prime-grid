"""A sparse local cubic basis and sections of actual partial spectral traces."""
from collections import Counter
from functools import cache

from quadratic_line_radius_strip_singular_grid_cmcubic import advance, by_t, field, rot
from quadratic_line_radius_strip_singular_grid_cmcycle import closed_walks, determinant, graph
from quadratic_line_radius_strip_singular_grid_cmdyadic import multiply, positions, square
from quadratic_line_radius_strip_singular_grid_cmslope import (
    eigenpair, power, scaled_table, translate,
)


def y_power(value, exponent, width):
    mask = (1 << width)-1
    for j in positions(exponent % width):
        value ^= value << (1 << j)
        value &= mask
    return value & mask


@cache
def basis(width):
    mask = (1 << width)-1
    artin = 3
    for a in range(1, width.bit_length()-1):
        artin ^= multiply(12, 1 ^ y_power(1, -(1 << a), width), mask)
    assert (square(artin, mask) ^ multiply(12, artin, mask)) == (1 ^ square(12, mask))
    return artin


def expand(p, q, width, wrong=False):
    artin = 3 if wrong else basis(width)
    word = 0
    for j in positions(p):
        word ^= y_power(1 << (2*j), j, width)
    for j in positions(q):
        word ^= y_power(artin << (2*j), j, width)
    return word


def split(word, size):
    p = q = 0
    for j in range(size):
        high = (word >> (2*j)) & 3
        lead = high & 1
        other = (high >> 1) ^ (lead & (j % 2))
        p ^= (lead ^ other) << j
        q ^= other << j
        word ^= expand((lead ^ other) << j, other << j, 2*size)
        assert not word % (1 << (2*j+2))
    return p, q


def residue(series, index, want_p, width):
    if want_p:
        series = multiply(series, basis(width) ^ 12, (1 << width)-1)
    return (y_power(series, -index-2, width) >> (2*index+1)) & 1


def quotient(numerator, n, width):
    mask = (1 << width)-1
    step = y_power(1 << (2*n), n, width)
    while step:
        numerator ^= multiply(numerator, step, mask)
        step = square(step, mask)
    return numerator


def combined(coefficients, n, size):
    ordinary = special = 0
    for i, (p, q) in enumerate(coefficients):
        ordinary ^= p << (i*n)
        special ^= q << (i*n)
    k = size.bit_length()-1
    def select(poly, offset):
        return sum(((poly >> (j*size+offset)) & 1) << j for j in range(n+1))
    result = select(ordinary, 0)
    for a in range(1, k):
        result ^= select(special, (1 << a)-1)
    last = select(special, size-1)
    assert last.bit_length() <= n
    return result, last


def xor_state(left, right):
    return tuple(x ^ y for x, y in zip(left, right))


def divided(state, n):
    a, b, c = state
    low = rot(a, -1, n)
    return b ^ low, c, low


@cache
def folded(n, bits, high, wrap):
    # At n=1, U=1 and T^3+T+1 is irreducible over the binary field.
    period = 3 if n == 1 else field(n)
    modulus = (1 << period)-1
    bound = 1 << bits
    indices = 0
    for j in range(1, bits):
        if (high+(1 << j) >= bound) == wrap:
            indices ^= 1 << (j % period)
    u = (high-bound*(1+int(wrap))) % modulus
    v = -bound % modulus
    state, extra = (1, 0, 0), (0, 0, 0)
    for j in reversed(range(period)):
        a, b = (u >> j) & 1, (v >> j) & 1
        state = advance(state, a, b, n)
        extra = advance(extra, a, b, n)
        if indices >> j & 1:
            extra = xor_state(extra, divided(state, n))
    return state, extra


def contraction(data, n, k, bits, high, wrong=False):
    p, q = data
    state, first = folded(n, bits, high, False)
    _, second = folded(n, bits, high, True)
    extra = first[0] ^ (0 if wrong else second[0])
    if (bits-1+k) % 2:
        extra ^= state[0]
    left = state[0]
    right = state[0] ^ by_t(state, n)[0] ^ rot(extra, 1, n)
    def dot(poly, row):
        return sum((row >> (-j % n)) & 1 for j in positions(poly)) % 2
    return dot(p, left) ^ dot(q, right)


def distant(n):
    bits = 2*field(n)+5
    bound = 1 << bits
    high = bound-bound//11+1
    for wrap in (False, True):
        expected = (0, 0, 0)
        for j in range(1, bits):
            index = high+(1 << j)
            if (index >= bound) != wrap:
                continue
            state = (1, 1 << (n-1), 1 << (n-1))
            for a in reversed(range(bits)):
                state = advance(state, (index >> a) & 1, 0, n)
            expected = xor_state(expected, state)
        assert folded(n, bits, high, wrap)[1] == expected
    return bits-1


def check(n, roots, walks):
    stats = Counter()
    traces = [power(g, n, 64)[1] for g in roots]
    for size in (2, 4, 8, 16, 32):
        coefficients = []
        for i in range(size):
            word = y_power(traces[i] << n, -n*i, 2*size)
            pair = split(word, size)
            coefficients.append(pair)
            assert expand(*pair, 2*size) == word
            for j in range(size):
                for a in (0, 1):
                    assert residue(word, j, a == 0, 2*size) == (pair[a] >> j) & 1
                    stats["residues"] += 1
        data = combined(coefficients, n, size)
        k = size.bit_length()-1
        for b in range(1, 7-k):
            period = 1 << b
            width = period*size
            low = tail = 0
            for i in range((width-1)//(2*n)+1):
                old = y_power(traces[i] << n, -n*i, width)
                truncated = expand(*coefficients[i % size], width)
                low ^= y_power(truncated << (2*n*i), n*i, width)
                tail ^= y_power((old ^ truncated) << (2*n*i), n*i, width)
            actual = walks[width][n]
            assert translate(low ^ tail) == actual
            projected = sum(((translate(low) >> (size*j)) & 1) << j for j in range(period))
            p, q = data
            p ^= q
            if k % 2:
                p ^= q << 1
            for wrong in (False, True):
                answer = translate(quotient(expand(p, q, period, wrong), n, period))
                if wrong:
                    stats["wrong basis"] += (answer ^ projected).bit_count()
                else:
                    assert answer == projected
            for high in range(1, period, 2):
                expected = (projected >> high) & 1
                value = contraction(data, n, k, b, high)
                assert value == expected
                stats["coordinates"] += 1
                stats["low one"] += value
                stats["wrong wrap"] += contraction(data, n, k, b, high, True) != value
                stats["tail one"] += value != ((actual >> (size*high)) & 1)
    print("Root and walk checks", n, dict(stats))
    return stats


def slope_traces(coefficients, cut, width):
    """Logarithmic derivative in X of the rescaled true determinant."""
    rows = [set() for _ in range(width)]
    for j, coeff in enumerate(coefficients):
        offset = 2*cut*(cut-j)
        assert max(64, (j*j+1)//2)+offset >= width
        for a in positions(coeff):
            degree = a+offset
            assert degree >= 0
            if degree < width:
                rows[degree].add(j-2*cut)
    assert rows[0] == {0}
    result = []
    for d, poly in enumerate(rows):
        value = {j for j in poly if j % 2}
        for low in range(1, d+1):
            for j in rows[low]:
                value.symmetric_difference_update(x+j for x in result[d-low])
        result.append(value)
    return result


def boundaries(roots):
    size = 4
    coeffs = [translate(x) for x in determinant(graph(5))]
    tails = [slope_traces(coeffs, b, 2*size) for b in range(size+1)]
    stats = Counter()
    for n in (1, 3, 5, 7):
        traces = [power(g, n, 2*size)[1] for g in roots[:size]]
        pairs = [split(y_power(x << n, -i*n, 2*size), size) for i, x in enumerate(traces)]
        for r in range((n+1)*size):
            cut = max(0, (r-size+n)//n)
            for a in (0, 1):
                expected = 0
                for i, pair in enumerate(pairs):
                    j = r-i*n
                    if 0 <= j < size:
                        expected ^= (pair[a] >> j) & 1
                def local(b):
                    j = r-b*n
                    if not 0 <= j < size:
                        return 0
                    # Y^(-r-2) remains at the original absolute residue.
                    series = sum((n in row) << k for k, row in enumerate(tails[b]))
                    if a == 0:
                        series = multiply(series, basis(2*size) ^ 12, (1 << (2*size))-1)
                    return (y_power(series, -r-2, 2*size) >> (2*j+1)) & 1
                value = local(cut) ^ local(size)
                assert expected == value
                stats["checked"] += 1
                stats["one"] += value
                stats["missed subtraction"] += value != local(cut)
    assert stats["missed subtraction"]
    print("Determinant boundaries", dict(stats))


def absolute_blocks(roots, walks):
    stats = Counter()
    coeffs = [translate(x) for x in determinant(graph(5))]
    cuts = [slope_traces(coeffs, a, 8) for a in range(5)]
    for n in (1, 3, 5, 7, 11, 13):
        traces = [power(g, n, 64)[1] for g in roots]
        for size in (2, 4, 8, 16, 32):
            k = size.bit_length()-1

            def block(t, width):
                value = 0
                for i in range((t*size+n-1)//n, ((t+1)*size+n-1)//n):
                    if 2*n*i+n >= t*size*2+width:
                        break
                    value ^= traces[i] << (2*n*i+n-2*t*size)
                return y_power(value, -t*size, width)

            pairs = []
            left = right = 0
            for t in range(n):
                a = (t*size+n-1)//n
                x = n*a-t*size
                tail = 0
                for i in range(a, len(traces)):
                    if 2*n*(i-a)+n >= 2*size:
                        break
                    tail ^= traces[i] << (2*n*(i-a)+n)
                tail &= (1 << (2*size))-1
                if size == 4:
                    true_cut = sum((n in row) << j for j, row in enumerate(cuts[a]))
                    assert tail == true_cut
                    stats["cone cuts"] += 1
                shifted = tail << (2*x)
                first = (shifted & ((1 << size)-1)).bit_count() % 2
                second = (shifted & ((1 << (2*size))-1)).bit_count() % 2
                second ^= (1 ^ (t % 2))*first
                pair = split(block(t, 2*size), size)
                pairs.append(pair)
                p, q = pair
                check = p & 1
                for j in range(1, k):
                    check ^= (q >> ((1 << j)-1)) & 1
                assert first == check and second == q >> (size-1)
                stats["two-bit cuts"] += 1
                stats["odd t correction"] += (t % 2)*first
                left ^= first << t
                right ^= second << t
            for b in range(1, 7-k):
                width = size << b
                low = tail = 0
                for t in range(1 << (b-1)):
                    part = expand(*pairs[t % n], width)
                    actual = block(t, width)
                    low ^= y_power(part << (2*t*size), t*size, width)
                    tail ^= y_power((actual ^ part) << (2*t*size), t*size, width)
                assert translate(low ^ tail) == walks[width][n]
                word = translate(low)
                for h in range(1, 1 << b, 2):
                    value = contraction((left, right), n, k, b, h)
                    assert value == (word >> (size*h)) & 1
                    stats["odd addresses"] += 1
                    stats["low ones"] += value
                    stats["omitted remainder"] += value != (walks[width][n] >> (size*h)) & 1
    assert stats["odd t correction"]
    print("Absolute blocks", dict(stats))


if __name__ == "__main__":
    table = scaled_table(127, 64)
    roots = [eigenpair(i, 64, table) for i in range(32)]
    walks = {2 << h: closed_walks(graph(h), 13) for h in range(1, 6)}
    boundaries(roots)
    absolute_blocks(roots, walks)
    totals = Counter()
    for n in (5, 7, 11, 13):
        totals += check(n, roots, walks)
    assert all(totals[key] for key in ("wrong basis", "tail one", "wrong wrap"))
    print("Total", dict(totals))
    print("Distant shifts", sum(distant(n) for n in (5, 7, 11, 13)))
