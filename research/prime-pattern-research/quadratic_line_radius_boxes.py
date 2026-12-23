"""One guard bit, unsigned product boxes, sign orders and actual trace checks."""

from collections import Counter
from itertools import product
from math import isqrt

import numpy as np
from flint import ctx

from primitive import multiply
from quadratic_line_middle import divisors
from quadratic_line_radius import H, K_BITS, X_BITS
from quadratic_line_radius_code import Decoder
from quadratic_line_radius_jet import subset_transform
from quadratic_line_radius_orientation import selected
from theta_decode import Field, powers


def in_box(d, e, a):
    return d.bit_length()+e.bit_length() <= 2*a+1


def coefficient(label, a):
    return sum(selected(d) and in_box(d, label//d, a) for d in divisors(label))


def literal(a):
    bound = 1 << (2*a+1)
    rows = np.zeros(bound, dtype=np.uint8)
    for j in range(1, 2*a):
        length = 1 << (2*a-j)
        for d in range(2**j+1, 2**(j+1), 2):
            if selected(d):
                rows[d:d*length:2*d] ^= 1
    return rows


def shorter_boxes(d, e, a, high):
    j = d.bit_length()-1
    k = e.bit_length()-1
    if j+k <= 2*a-2:
        return True
    return (high and j+k == 2*a-1
            and (2*d < 3*2**j or 2*e < 3*2**k))


def literal_short(a):
    """Accumulate core and boundary with both weight rules in the sign quotient."""
    bound = 2**(2*a)
    result = np.zeros((2, 2, bound//2), dtype=np.int64)
    for j in range(2*a):
        edge = 2**(2*a-1-j)
        for d in range(2**j | 1, 2**(j+1), 2):
            end = 2*edge if 2*d < 3*2**j else (3*edge+1)//2
            for layer, (lower, upper) in enumerate(((1, edge), (edge | 1, end))):
                e = np.arange(lower, upper, 2, dtype=np.int64)
                r = e*d % bound
                index = np.minimum(r, bound-r)
                np.add.at(result[layer, 0], index, int(selected(d)))
                np.add.at(result[layer, 1], index, d % 4)
    result[1] += result[0]
    return result


def shorter_checks(n, a, count, extra, table, stats):
    bound = 2**(2*a)
    high = 2*n > bound
    selector = lift = unweighted = 0
    for m in (n, bound-n, bound+n, 2*bound-n):
        ds = divisors(m)
        retained = [d for d in ds if shorter_boxes(d, m//d, a, high)]
        if m == n:
            assert len(retained) == len(ds)
        elif m == bound+n:
            assert not retained
        else:
            assert sum(retained) % 4 == 0
            assert sum(map(selected, retained)) % 2 == 0
            stats["admitted mirror terms"] += len(retained)
        selector += sum(map(selected, retained))
        lift += sum(retained)
        unweighted += len(retained)
    assert selector % 2 == count % 2 and lift % 4 == (2*count) % 4
    assert unweighted % 2 == 0
    if table is not None:
        index = min(n, bound-n)
        assert table[int(high), 0, index] == selector
        assert table[int(high), 1, index] % 4 == lift % 4
        stats["literal shorter products"] += 1
    if a >= 9:
        stats["unweighted lift errors"] += (unweighted//2-count) % 2
        stats["unweighted binary errors"] += count % 2
        stats["high labels" if high else "low labels"] += 1
        stats["high wraps" if high else "low wraps"] += extra


def field_cycle(rows, decoder, stats):
    """Degree eleven and degree thirty-two are coprime. Use the tag bit basis."""
    class SmallField(Field):
        def __init__(self):
            self.degree = 11
            self.order = 2**11-1
            self.modulus = 2**11+5

    field = SmallField()
    order = field.order
    lut = np.array(powers(field, 2, order), dtype=np.int64)
    assert len(set(lut)) == order and field.mul(int(lut[-1]), 2) == 1
    indices = np.arange(order)
    values = np.zeros(order, dtype=np.int64)
    for j in np.flatnonzero(rows):
        values ^= lut[indices*j % order]
    assert np.count_nonzero(values) >= (order+1)//2
    stats["live product phases"] += int(np.count_nonzero(values))
    for scale in (1, 3, 5):
        labels = [31**2-32*(scale*t)**2 for t in range(1, isqrt(30)//scale+1, 2)]
        masks = np.zeros((32, order), dtype=np.int64)
        for i, n in enumerate(labels):
            for bit in range(32):
                if decoder.tags[i] >> bit & 1:
                    masks[bit] ^= lut[-n*indices % order]
        live = (values != 0) & masks.any(axis=0)
        assert int(live.sum()) > order/2-32
        stats["live weighted phases"] += int(live.sum())
        word = 0
        for bit in range(32):
            residue = 0
            for left, right in zip(values, masks[bit]):
                if left and right:
                    residue ^= field.mul(int(left), int(right))
            assert residue in (0, 1)
            word |= residue << bit
        assert word == decoder.encode(i for i, n in enumerate(labels) if rows[n])
        stats["literal trace words"] += 1


def order(poly):
    return (poly & -poly).bit_length()-1 if poly else float("inf")


def hasse(values):
    coeffs = subset_transform(values, upper=True)
    return int.from_bytes(np.packbits(coeffs, bitorder="little").tobytes(), "little")


def log_index(order_size):
    modulus = 4*order_size
    pos = np.empty(order_size, dtype=np.int64)
    g = 1
    for i in range(order_size):
        pos[i] = g
        g = 5*g % modulus
    assert g == 1 and pos[order_size//2] == 1+modulus//2
    return pos


def full_hasse(rows, a, stats):
    x = 2**a
    size = x*x//2
    pos = log_index(size)
    positive = rows[pos]
    negative = rows[-pos]
    combined = positive ^ negative
    assert order(hasse(combined)) == x//2-1
    assert order(hasse(positive)) == order(hasse(negative)) == 7*x//16-1
    stats["literal Hasse products"] += 1
    start, step = 3*x//4, 2*x
    assert pos[start] % (8*x) == 1+5*x
    # [g^(start+step*h)] from the Hasse coefficients of (1+g).
    transformed = subset_transform(combined, upper=True).reshape(-1, step)
    mask = np.arange(step) & start == start
    traced = np.bitwise_xor.reduce(transformed[:, mask], axis=1)
    recovered = subset_transform(traced, upper=True)
    assert np.array_equal(recovered, combined[start::step])
    assert np.all(pos[start::step] % (8*x) == 1+5*x)
    wrong = np.arange(step) & (start-x//4) == start-x//4
    wrong_word = subset_transform(np.bitwise_xor.reduce(transformed[:, wrong], axis=1),
                                  upper=True)
    stats["missing class bit errors"] += np.count_nonzero(recovered != wrong_word)
    prefix = traced.copy()
    prefix[len(prefix)//2:] = 0
    stats["low orders only errors"] += np.count_nonzero(
        subset_transform(prefix, upper=True) != recovered)
    stats["recovered cyclic cells"] += len(recovered)


def channel_orders(a, stats):
    """Work modulo 2X. The first orders of the total are below X/2."""
    x = 2**a
    size = x//2
    pos = log_index(size)
    powers_by_class = np.empty(2*x, dtype=np.int64)
    powers_by_class[pos] = powers_by_class[-pos] = np.arange(size)

    def channels(r, shell):
        if (not shell and r >= a+2) or (shell and r >= a+3):
            return 0, 0
        bits = np.zeros((2, size), dtype=np.uint8)
        lower = 2**r if shell else 0
        limit = 2**(r+1) if shell else 2**r
        for d in range(lower+1, limit, 2):
            if not shell or selected(d):
                bits[(d//2) % 2, powers_by_class[d % (2*x)]] ^= 1
        return hasse(bits[0] ^ bits[1]), hasse(bits[1])

    prefixes = {r: channels(r, False) for r in range(1, 2*a)}
    shells = {j: channels(j, True) for j in range(1, 2*a)}
    for r in range(2, a+2):
        p, q = prefixes[r]
        assert min(size, order(p)) == min(size, 2**(r-1)-1)
        assert min(size, order(q)) == min(size, 2**(r-2)-1)
        stats["prefix orders"] += 1
    for j in range(4, a+3):
        left, right = shells[j]
        assert min(size, order(left)) == min(size, 2**(j-3))
        assert min(size, order(right)) == min(size, 2**(j-4))
        stats["shell orders"] += 1

    unsigned = minus = 0
    for j in range(1, 2*a):
        left, right = shells[j]
        p, q = prefixes[2*a-j]
        unsigned ^= multiply(left, p)
        minus ^= multiply(left, q) ^ multiply(right, p)
    regrouped = multiply(shells[1][1], prefixes[2*a-1][0])
    for j in range(1, 2*a-1):
        b = 2*a-j
        left = shells[j][0]
        prev = prefixes[b-1][0]
        pair = left ^ shells[j+1][1]
        change = prefixes[b][1] ^ prev
        regrouped ^= multiply(pair, prev) ^ multiply(left, change)
        if j >= 4:
            assert min(size, order(pair)) == min(size, 2**(j-2)-1)
        if b >= 3:
            assert min(size, order(change)) == min(size, 3*2**(b-3)-1)
        stats["regroupings"] += 1
    assert regrouped == minus and order(minus) == 7*x//16-1
    assert order(unsigned) == size-1 and order(minus ^ unsigned) == order(minus)


def high_index_parameters(x):
    modulus = 2*x*x
    origin = (pow(5, 3*x//4, modulus)-1)//x
    step = (pow(5, 2*x, modulus)-1)//(8*x)
    assert origin % 8 == 5 and step % 2
    return origin, pow(step, -1, x//4)


def indices(x, m, slopes):
    origin, inverse = high_index_parameters(x)
    start = (x-2-m-origin)//8
    return [(start-m*((t*t-1)//8))*inverse % (x//4) for t in slopes]


def mask_word(x, m, slopes, decoder, coefficients, stats):
    ledger = np.zeros(x//4, dtype=np.uint32)
    for i, high in enumerate(indices(x, m, slopes)):
        ledger[high] ^= decoder.tags[i]
    upper = subset_transform(ledger)
    inclusion = np.arange(2*x) & (3*x//4) == 3*x//4
    # Only the columns of the fixed low-word condition enter this scalar.
    high_coefficients = np.bitwise_xor.reduce(coefficients[:, inclusion], axis=1)
    word = int(np.bitwise_xor.reduce(high_coefficients*upper))
    wrong = int(np.bitwise_xor.reduce(high_coefficients*subset_transform(ledger, upper=True)))
    stats["opposite subset errors"] += word != wrong
    stats["nonempty mask blocks"] += int(np.count_nonzero(upper))
    stats["mask words"] += 1
    return word


def seed_law(stats):
    for a in range(5, 16, 2):
        x = 2**a
        for width in range(3, min(a-1, 9)+1):
            for r in range(1, min(4, width-2)+1):
                n = 2**r
                slopes = range(1, 2*n, 2)
                distribution = Counter()
                for i in range(2**width):
                    m = (7*(13+2*i))**2
                    values = indices(x, m, slopes)
                    low = [v % n for v in values]
                    assert sorted(low) == list(range(n))
                    position = low.index(0)
                    high = values[position]
                    label = (x-1)**2-x*m*slopes[position]**2
                    assert pow(5, 3*x//4+2*x*high, 2*x*x) == label % (2*x*x)
                    distribution[position, (high//n) % (2**(width-1)//n)] += 1
                    stats["seed draws"] += 1
                    stats["first slope wrong"] += position != 0
                assert len(distribution) == 2**(width-1) and set(distribution.values()) == {2}
                stats["joint uniform laws"] += 1
    length = K_BITS-H-36-14
    assert length == 82_292_708
    assert (length-80_000_000)**2*1000 > 2*length*694*46_000
    assert X_BITS-1+40_000_000 == 206_096_416


def checked_labels(a, decoder, rows, stats):
    x = 2**a
    bound = x*x
    table = literal_short(a) if rows is not None else None
    if rows is not None:
        pos = log_index(bound//2)
        unsigned = rows[pos] ^ rows[-pos]
        coefficients = subset_transform(unsigned, upper=True).reshape(-1, 2*x)
    for wheel, u in product((1, 7), range(1, 12, 2)):
        slopes = range(1, isqrt(x-2)//(wheel*u)+1, 2)
        if not slopes:
            continue
        word = alias = folded = square = 0
        for i, t in enumerate(slopes):
            n = (x-1)**2-x*(wheel*u*t)**2
            ds = divisors(n)
            count = sum(selected(d) and in_box(d, n//d, a) for d in ds)
            assert 2*count == len(ds)
            assert (n-1)//x % 8 == 5
            mirror = 2*bound-n
            reflected = divisors(mirror)
            for d in reflected[:len(reflected)//2]:
                e = mirror//d
                if in_box(d, e, a):
                    assert d > 1 and d*d % x != 1 and selected(d) == selected(e)
                    stats["mirror cancellations"] += 1
            assert sum(selected(d) and in_box(d, mirror//d, a) for d in reflected) % 2 == 0
            extra = coefficient(n+bound, a) % 2
            lower_mirror = coefficient(bound-n, a) % 2
            shorter_checks(n, a, count, extra, table, stats)
            hole = sum(selected(d) and max(d, n//d) < x for d in ds) % 2
            if n == 641 and x == 128:
                assert coefficient(bound+n, a) == 5 and lower_mirror == 0
                stats["641 witness"] += 1
            if rows is not None:
                assert count % 2 == rows[n] and not rows[mirror]
                assert rows[n+bound] == extra and rows[bound-n] == lower_mirror
                for period in (bound-1, 2*bound-1):
                    assert np.bitwise_xor.reduce(rows[n::period]) == count % 2
                    stats["odd cycle checks"] += 1
            tag = decoder.tags[i]
            if count % 2:
                word ^= tag
            if count % 2 ^ extra:
                alias ^= tag
            if count % 2 ^ extra ^ lower_mirror:
                folded ^= tag
            if hole:
                square ^= tag
            if a >= 9:
                stats["labels"] += 1
                stats["ordinary aliases"] += extra
                stats["unsigned aliases"] += extra ^ lower_mirror
                stats["lost square coefficients"] += hole != count % 2
        if rows is not None:
            assert mask_word(x, (wheel*u)**2, slopes, decoder, coefficients, stats) == word
        if a >= 9:
            stats["batches"] += 1
            stats["ordinary word errors"] += word != alias
            stats["unsigned word errors"] += word != folded
            stats["side-X word errors"] += word != square


def main():
    ctx.threads = 1
    decoder = Decoder(362)
    stats = Counter()
    for a in range(5, 11):
        channel_orders(a, stats)
    seed_law(stats)
    for a in range(5, 20, 2):
        rows = literal(a) if a <= 9 else None
        if rows is not None:
            limit = min(2048, 2**(2*a))
            for n in range(1, limit, 2):
                assert rows[n] == sum(selected(d) for d in divisors(n)) % 2
            stats["ordinary prefix"] += limit//2
            full_hasse(rows, a, stats)
            if a == 5:
                field_cycle(rows, decoder, stats)
        checked_labels(a, decoder, rows, stats)
    print("Guard and Hasse controls", dict(stats))
    assert stats["labels"] == 1528 and stats["batches"] == 65
    for key in ("641 witness", "ordinary word errors", "unsigned word errors",
                "side-X word errors", "low orders only errors", "missing class bit errors",
                "unweighted lift errors", "unweighted binary errors",
                "first slope wrong", "opposite subset errors"):
        assert stats[key], key
    assert 2*X_BITS-30 == 332_192_804
    assert X_BITS-1-67 == 166_096_349


if __name__ == "__main__":
    main()
