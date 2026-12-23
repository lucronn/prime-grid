"""Signed binary child differences, raw cyclotomic valuation and filtered checks."""

from collections import Counter
from math import gcd

from quadratic_line_radius_strip_singular_grid_cmspinjoin import spin
from quadratic_line_radius_strip_singular_grid_cmspinpanels import address, log_table, words
from quadratic_line_radius_strip_singular_grid_cmspinprefix import ENDS, linear


def low_bit(value):
    return (value & -value).bit_length()-1


def advance(states, coefficient, remaining=3, overlaps=True):
    # Masks record whether either of the next two vertices is already covered.
    result = [0]*4
    for mask, poly in enumerate(states):
        for choices in range(1 << remaining):
            if not choices and not mask & 1:
                continue
            covered = mask | choices | 1
            uses = 2*choices.bit_count()-(choices & 1)
            extra = mask.bit_count()+uses-covered.bit_count()
            if extra and not overlaps:
                continue
            value = poly << (extra+2*bool(choices & 4))
            if choices & 1:
                single = value
                for degree in range(2, 7):
                    if coefficient & degree == degree:
                        value ^= single << (degree-1)
            result[covered >> 1] ^= value & 63
    return tuple(result)


def finish(states, end, overlaps=True):
    penultimate, last = end
    states = advance(states, penultimate, 2, overlaps)
    final = advance(states, last, 1, overlaps)
    assert final[1:] == (0, 0, 0)
    return final[0]


def transfer():
    for start in range(1, 7):
        for length in (1, 2):
            for tail in words(length):
                total = sum((-1)**(3-sum(bits))*address((0,)*(start-1)+bits+tail, 4)
                            for bits in words(3))
                assert total % 16 == 0
    state = plain = (1, 0, 0, 0)
    for c in (5, 1):
        state = advance(state, c)
        plain = advance(plain, c, overlaps=False)
    history = {}
    omitted = wrong = 0
    for r in range(4, 60):
        if state in history:
            start = history[state]
            assert r-start == 24
            print("State repeats", start, r, "overlap/linear controls", omitted, wrong)
            return
        history[state] = r
        row = []
        for end in ENDS:
            poly = finish(state, end)
            assert poly
            delta = low_bit(poly)
            assert (delta > 0) == (r % 3 == 2)
            if r % 3 == 2:
                assert (delta == 1) == bool((r//3+(end[1] % 4 == 3)) % 2)
            row.append(delta)
            omitted += finish(plain, end, False) != poly
            wrong += finish(state, (5, 5)) != poly
        if r % 3 == 2:
            print("Length, excesses", r, row)
        state = advance(state, 5)
        plain = advance(plain, 5, overlaps=False)
    raise AssertionError("Missing transfer period")


def excess(r, end):
    state = (1, 0, 0, 0)
    for c in [5, 1]+[5]*((r-4) % 24):
        state = advance(state, c)
    return low_bit(finish(state, end))


def valuation(differences):
    if not any(differences):
        return None
    common = min(low_bit(x) for x in differences if x)
    support = [i for i, x in enumerate(differences) if (x >> common) & 1]
    # Lucas' theorem for the basis change from powers of xi to powers of xi-1.
    for k in range(len(differences)):
        if sum((i & k) == k for i in support) % 2:
            assert len(support) >= 1 << k.bit_count()
            return common*len(differences)+k
    raise AssertionError("Missing first odd coefficient")


def verify_counts(r, suffix, kind, counts, stats):
    layers = [counts]
    while len(layers[-1]) > 1:
        row = layers[-1]
        half = len(row)//2
        layers.append([row[i]+row[i+half] for i in range(half)])
    layers.reverse()
    for j in range(2, len(layers)):
        half = 1 << (j-1)
        row = layers[j]
        diff = [row[x]-row[x+half] for x in range(half)]
        order = valuation(diff)
        stats["valuations"] += 1
        if kind == "raw":
            assert order is None or order >= r
            if r % 3 != 2:
                assert order == r
            if j >= 4:
                end = tuple(linear(r, suffix)[-2:])
                assert order == r+excess(r, end)
                stats["exact high levels"] += 1
        elif order is not None and order < r:
            stats[kind+" losses"] += 1
    for m in range(1, len(layers)):
        for y, answer in enumerate(layers[m]):
            total = layers[0][0]
            one_short = total
            for j in range(1, m+1):
                index = y % (1 << j)
                other = index ^ (1 << (j-1))
                diff = layers[j][index]-layers[j][other]
                total += (diff % (1 << (m-j+2))) << (j-1)
                one_short += (diff % (1 << (m-j+1))) << (j-1)
            assert total % (2 << m) == (answer % 2) << m
            stats["bits"] += 1
            stats[kind+" short errors"] += ((one_short >> m) & 1) != (answer & 1)


def samples(lengths):
    stats = Counter()
    for r in lengths:
        for tail in (1, 2):
            for suffix in words(tail):
                counts = {name: [0]*64 for name in ("raw", "primitive", "TF7", "TF23")}
                for bits in words(r):
                    signs = [1-2*x for x in bits+suffix]
                    signs[0] *= -1
                    signs[-1] *= -1
                    a, z, b = spin(signs, False)
                    n = (8 << (2*len(signs)))-z*z
                    assert n == 2*a*a+5*b*b
                    key = log_table(6)[z % 256]
                    counts["raw"][key] += 1
                    stats["words"] += 1
                    if gcd(a, b) == 1:
                        counts["primitive"][key] += 1
                        counts["TF7"][key] += n % 7 != 0
                        counts["TF23"][key] += gcd(n, 7*17*23) == 1
                for kind, histogram in counts.items():
                    verify_counts(r, suffix, kind, histogram, stats)
    print("Free lengths", lengths[0], lengths[-1], dict(stats))


def sharp():
    for m in range(1, 9):
        for j in range(1, m+1):
            parent = 1 << (j-1)
            left = [int(i % (2*parent) == 0) for i in range(1 << m)]
            right = [int(i % (2*parent) == parent) for i in range(1 << m)]
            assert left[0] != right[0] and sum(left) == sum(right)
            for level in range(1, m+1):
                step = 1 << level
                changed = sum(left[::step])-sum(right[::step])
                other = sum(left[step//2::step])-sum(right[step//2::step])
                assert changed-other == ((1 << (m-j+1)) if level == j else 0)
    m = 166490621
    k = 166490646
    assert k % 24 == 6 and k-m == 25
    assert (excess(k-1, (1, 7)), excess(k-1, (5, 1))) == (3, 1)
    assert k+5 < 1 << 28
    bits = (m-27)*(m-26)//2-1
    assert bits == sum(m-j+2 for j in range(29, 51))+(m-49)*(m-48)//2-1
    print("Levels from 29, uncompressed modular bits", m-28, bits)
    print("Support per high level, at least", 1 << k.bit_count())


def independent():
    # Accumulate the complete ordinary integer multiplicities modulo the log period.
    from math import comb
    from quadratic_line_radius_strip_singular_grid_cmfivebranch import START, step

    def move(table, signs):
        updated = Counter()
        for state, multiplicity in table.items():
            for sign in signs:
                child = tuple(x % 64 for x in step(state, sign))
                updated[child] += multiplicity
        return updated

    table = Counter({START: 1})
    tested = 0
    for r in range(1, 105):
        table = move(table, (-1, 1))
        if r < 4:
            continue
        for tail in (1, 2):
            for suffix in words(tail):
                final = table
                for bit in suffix:
                    final = move(final, (1-2*bit,))
                values = Counter()
                for (_, _, x), multiplicity in final.items():
                    values[log_table(4)[x]] += multiplicity
                coefficients = [sum(comb(i, h)*(values[i]-values[i+8]) for i in range(h, 8))
                                for h in range(8)]
                order = min(8*low_bit(a)+h for h, a in enumerate(coefficients) if a)
                end = tuple(linear(r, suffix)[-2:])
                assert order == r+excess(r, end)
                tested += 1
    print("Finite-state order-16 replays", tested)


if __name__ == "__main__":
    transfer()
    samples(range(4, 9))
    samples(range(9, 13))
    sharp()
    independent()
