"""True forward/backward Cartier products, including signed address projection."""

from collections import Counter
from math import comb

from quadratic_line_radius_strip_singular_grid_cmbridge import change, integer_word, to_z
from quadratic_line_radius_strip_singular_grid_cmdyadic import (
    delta, even, group, multiply, positions, ratios, square,
)


def quad(i):
    return sum(1 << (2*j) for j in positions(i))


def in_cusp(poly, mask):
    """Substitute X = V(1+V)^5 by binary submasks."""
    result = 0
    for power in positions(poly):
        sub = 5*power
        while True:
            result ^= 1 << (power+sub)
            if not sub:
                break
            sub = (sub-1) & (5*power)
    return result & mask


def coefficients():
    limit = 1023
    mask = (1 << (limit+1))-1
    x = delta(limit)
    powers = [1]
    for _ in range(limit):
        powers.append(multiply(x, powers[-1], mask))
    word = [change(f, powers) for f in group(ratios(5, limit))]
    doubled = [square(f, mask) for f in word]
    c = []
    for i, f in enumerate(word):
        for j in range(i):
            f ^= multiply(c[j], doubled[i-j], mask)
        assert f.bit_length()-1 == quad(i)
        c.append(f)
    high = (1 << (6*quad(31)+1))-1
    return [in_cusp(g, high) for g in c], [in_cusp(g, mask) for g in word]


def advance(state, c):
    degree = max(f.bit_length() for f in c)
    mask = (1 << (2*degree))-1
    out = [0]*len(c)
    for i, value in enumerate(state):
        if not value:
            continue
        for j, coefficient in enumerate(c[:len(c)-i]):
            if coefficient.bit_count() < value.bit_count():
                out[i+j] ^= multiply(coefficient, value, mask)
            else:
                out[i+j] ^= multiply(value, coefficient, mask)
    return [even(word >> 1) for word in out]


def entry(rows, degree):
    return sum((row >> degree & 1) << i for i, row in enumerate(rows))


def val(word):
    return (word & -word).bit_length()-1 if word else 32


def matching(bits, pairs, missing=True):
    """Each one of bits stands for a pair of consecutive occupied sites."""
    runs = format(bits, f"0{pairs}b")[::-1].split("0")
    for i, run in enumerate(runs):
        if run and len(run) % 3 == (1 if missing and not i else 2):
            return False
    return True


def backward_checks(back):
    mismatches = total = 0
    for pairs in range(1, 6):
        for bits in range(1 << pairs):
            word = entry(back, 3*quad(bits))
            attained = val(word) == bits.bit_count()
            assert attained == matching(bits, pairs)
            mismatches += attained != matching(bits, pairs, False)
            total += 1
    assert mismatches
    print("Paired masks, admitting forbidden edge failures", total, mismatches)


def footprint(products, stats):
    """Test the upward shadow on actual nonzero products restricted to low slots."""
    for low_width in (1, 2, 4, 8):
        size = 32//low_width
        mask = (1 << size)-1
        for residue in range(low_width):
            cases = {}
            for zword in products:
                if (val(zword)+1) % low_width:
                    continue
                word = to_z(zword)
                projected = sum((word >> (residue+i*low_width) & 1) << i for i in range(size))
                leading = size-1-val(zword)//low_width
                assert projected.bit_count() % 2 == int(leading == size-1)
                coefficients = to_z(sum(1 << (size-1-i) for i in positions(projected)))
                assert val(coefficients) == size-1-leading
                # The truth table's subset transform is the reverse of this Pascal transform.
                shadow = sum(1 << j for j in range(size) if j & leading == leading)
                cases[leading] = (shadow, projected)
                stats["leading checks"] += 1
            values = list(cases.values())
            for subset in range(1, 1 << len(values)):
                support = covered = 0
                for i in positions(subset):
                    shadow, projected = values[i]
                    support |= shadow
                    covered |= projected
                assert (covered & mask).bit_count() >= support.bit_count()
                stats["footprint checks"] += 1


def pair_test(state, back, m, j, stats):
    limit = 1 << (2*j)
    total = 0
    actual = []
    for p in range(limit):
        left = entry(state, p)
        right = entry(back, limit-1-p)
        term = multiply(left, right, (1 << 32)-1)
        total ^= term
        stats["true products"] += bool(term)
        if p % 3 == 0 and term:
            for b in range(4, min(32-m, 1 << j), 4):
                if p != 3*quad(b) or not matching((1 << j)-1-b, j):
                    continue
                assert val(term) == m+j+b-b.bit_count()
                actual.append(term)
                stats["predicted products"] += 1
    label_word = integer_word(m+j, 256)
    minus = sum((label_word >> (2*i) & 1) << i for i in range(32))
    assert to_z(total) == minus
    stats["address checks"] += 32
    stats["odd"] += minus.bit_count()
    footprint(actual, stats)


def forward_checks(c, back):
    state = [1]+[0]*31
    stats = Counter()
    for n in range(1, 19):
        state = advance(state, c)
        m = n//2
        if n % 2 or m not in (2, 3, 5, 6, 8, 9):
            continue
        stride = 1 << m.bit_length()
        for b in range(stride, 32-m, stride):
            degree = 3*quad(b)
            assert state[m+b].bit_length()-1 == degree
            assert all(row.bit_length() <= degree for row in state[:m+b])
            stats["fresh forward" if m > 6 else "early forward"] += 1
        if m in (2, 3):
            for j in range(3, 6):
                pair_test(state, back, m, j, stats)
    print("Forward and joint", dict(stats))


def pricing():
    for lag, m in ((22, 24), (21, 24), (20, 23)):
        extra = lag+3-m
        assert extra in (0, 1)
        zeros = 57-m-extra
        j = 166096422-m
        assert j-6-extra-zeros == 166096422-63
        for s, varying, width in ((166094308, 2037, 224),
                                  (164915748, 1180597, 224),
                                  (164915748, 1180597, 100000)):
            assert j-s-extra > varying
            population = comb((varying+1)//2, zeros)
            sample = comb(width, zeros)
            threshold = population//(2*sample)
            exceptions = 2*sum(comb(width, a) for a in range(zeros))
            bits = width-exceptions.bit_length()
            assert threshold > 1 << 61 and exceptions < 1 << (width-bits)
            print("Lag, varying bits, width, floor, floor bits, exceptional exponent",
                  lag, varying, width, threshold, threshold.bit_length()-1, bits)


if __name__ == "__main__":
    multiplier, backward = coefficients()
    backward_checks(backward)
    forward_checks(multiplier, backward)
    pricing()
