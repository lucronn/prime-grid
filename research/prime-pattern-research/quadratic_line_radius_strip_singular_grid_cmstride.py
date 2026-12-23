"""Paired Newton sums, scalar projections, and congruences on leading masks."""
from collections import Counter
from math import comb, prod

from quadratic_line_radius_strip_singular_grid_cmcycle import closed_walks, graph
from quadratic_line_radius_strip_singular_grid_cmdyadic import multiply, positions
from quadratic_line_radius_strip_singular_grid_cmslope import (
    eigenpair, power, scaled_table, translate,
)


def differences(values):
    row = list(values)
    while row:
        yield row[0]
        row = [x ^ y for x, y in zip(row, row[1:])]


def terms(roots, n, width):
    values = [power(g, n, width)[1] for g in roots]
    mask = (1 << width)-1
    raw = [(v << ((2*i+1)*n)) & mask for i, v in enumerate(values)
           if (2*i+1)*n < width]
    delta = list(differences(values))
    paired, omitted = [], []
    reciprocal = sum(1 << j for j in range(0, width, 4*n))
    weight = reciprocal
    for r in range(len(delta)//2):
        if n+2*(2*n+1)*r >= width:
            break
        even, odd = delta[2*r:2*r+2]
        assert even & ((1 << (2*r+1))-1) == 1 << (2*r)
        assert odd & ((1 << (2*r+3))-1) == 0
        numerator = (even ^ ((even ^ odd) << (2*n))) << (n+4*n*r)
        omitted.append(numerator & mask)
        paired.append(multiply(weight, numerator, mask))
        weight = multiply(weight, reciprocal, mask)
    return raw, paired, omitted


def total(words):
    result = 0
    for word in words:
        result ^= word
    return translate(result)


def leading_masks(word, exponent, stats):
    width = 1 << exponent
    word_in_group = translate(word)
    order = (word & -word).bit_length()-1
    for shift in range(1, exponent):
        q = 1 << shift
        if (order+1) % q:
            continue
        expected = (width-order-1)//q
        for low in range(q):
            values = [(word_in_group >> (low+q*i)) & 1 for i in range(width//q)]
            for bit in range(exponent-shift):
                for i in range(len(values)):
                    if (i >> bit) & 1:
                        values[i] ^= values[i ^ (1 << bit)]
            assert max(i for i, v in enumerate(values) if v) == expected
            stats["leading masks"] += 1


def check_walks():
    bits = 36
    table = scaled_table(76, bits)
    roots = [eigenpair(i, bits, table) for i in range(20)]
    stats = Counter()
    for h in range(1, 5):
        width = 2 << h
        walks = closed_walks(graph(h), 25)
        lengths = (1, 7, 13, 19, 25) if h == 4 else (1, 7, 13, 19)
        for n in lengths:
            raw, paired, omitted = terms(roots, n, width)
            assert total(raw) == total(paired) == walks[n]
            stats["slots"] += width
            stats["fresh slots"] += width if n > 7 else 0
            stats["odd"] += walks[n].bit_count()
            stats["without denominator"] += (walks[n] ^ total(omitted)).bit_count()
            for stride, words in ((n, raw), (2*n+1, paired)):
                for r, word in enumerate(words):
                    assert word & -word == 1 << (n+2*stride*r)
                    stats["summands"] += 1
                    leading_masks(word, h+1, stats)
    assert stats["without denominator"]
    planned = 332192845
    for i in range(len(roots)):
        values = [power(g, planned, bits)[1] for g in roots[i:]]
        for r, d in enumerate(differences(values)):
            if r % 2:
                assert d & ((1 << (r+2))-1) == (i % 2) << (r+1)
            else:
                assert d & ((1 << (r+1))-1) == 1 << r
            stats["planned differences"] += 1
    print("Newton sums", dict(stats))


def coverage():
    stats = Counter()
    for c in (3, 5, 9, 15):
        block = c.bit_length()-1
        m = 2*block+2
        for char in range(1, c):
            for offset in range(m):
                distances = [(char << j) % c for j in range(offset, offset+block)]
                assert any(c <= 4*x <= 3*c for x in distances)
                stats["phase blocks"] += 1
        for occupied in range(1 << m):
            residues = {0}
            for j in positions(occupied):
                residues |= {(x+(1 << j)) % c for x in residues}
            good = all(sum(c <= 4*((a << j) % c) <= 3*c for j in positions(occupied))
                       >= 2*c.bit_length() for a in range(1, c))
            if good:
                assert len(residues) == c
                stats["Fourier certificates"] += 1
            # A high choice fixes a residue. Its low correction must be a submask.
            exact = {x % c for x in range(1 << m) if x & occupied == x}
            assert exact == residues
            stats["subset supports"] += 1
        for offset in range(3):
            shifts = range(offset, offset+2*c.bit_length()*block)
            for a in range(1, c):
                good = sum(c <= 4*((a << j) % c) <= 3*c for j in shifts)
                assert good >= 2*c.bit_length()
            residues = {0}
            for j in shifts:
                residues |= {(x+(1 << j)) % c for x in residues}
            assert len(residues) == c
            stats["full windows"] += 1
    assert stats["Fourier certificates"]
    print("Coverage", dict(stats))


def footprint():
    # Make the lower terms depend on non-leading input bits as well.
    stats = Counter()
    low_bits = 4
    high_bits = 4
    for c in (3, 5, 9):
        for target in range(c):
            eligible = [u for u in range(1 << (low_bits+high_bits))
                        if u % c == target and (u >> low_bits).bit_count() >= 2]
            table = []
            for u in eligible:
                values = 0
                for x in range(1 << (low_bits+high_bits)):
                    bit = int(x & u == u)
                    for v in (u//2, u-1, u//3):
                        bit ^= int(x & v == v)
                    values |= bit << x
                table.append(values)
            for sampled in range(1 << high_bits):
                if sampled.bit_count() != 3:
                    continue
                free = (sampled << low_bits) | ((1 << low_bits)-1)
                fixed_bit = ((1 << (low_bits+high_bits))-1) ^ free
                union = 0
                for u, values in zip(eligible, table):
                    if u & free == u:
                        union |= values
                for fixed in (0, fixed_bit):
                    cube = [x for x in range(1 << (low_bits+high_bits))
                            if x & fixed_bit == fixed]
                    actual = sum((union >> x) & 1 for x in cube)
                    forced = sum(any(u & x & free == u for u in eligible) for x in cube)
                    assert actual >= forced
                    stats["restricted cubes"] += 1
    print("Footprint", dict(stats))


def price():
    n = 332192845
    s = 164915749
    variable = 1180597
    for lag in (22, 21, 20):
        h = 166096422-lag-3
        assert h+1-s >= variable+52
        for c in (n, 2*n+1):
            assert c % 2 and c < 1 << 30
            shared = (pow(2, h, c)-(n+1)//2)*pow(pow(2, s-1, c), -1, c) % c
            print("Lag, modulus, required mask residue", lag, c, shared)
    correction = 1 << 17
    blocks = correction//29
    assert blocks == 4519
    small = sum(comb(blocks, j) for j in range(60))
    assert (small*(2*n+1) << 4040) < 63 << (blocks-6)
    # The factor 2^(−4040) leaves ample slack for the high-bit tail.
    sample = 1 << 18
    needed = 1 << 16
    assert sample == 4*needed
    # (16/27)^needed < (2/3)^needed < 2^(-needed/2).
    assert 3*16 < 2*27 and 2*2**2 < 3**2
    choices = variable-correction
    step = needed//8
    top = prod(choices-j*step for j in range(8))
    bottom = prod(sample-j*step for j in range(8))
    assert top > bottom << 17
    print("Nonzero terms exceed 2^", 17*step-1, "exception below 2^-4039")


if __name__ == "__main__":
    check_walks()
    coverage()
    footprint()
    price()
