"""Count sparse sections on translated, jointly aligned geometric coefficient queries."""

from collections import Counter
from functools import reduce
from itertools import product
from math import isqrt, prod
from operator import xor

from prime_norm_half_tags import polynomial, power, terms
from prime_norm_prefix import K_BITS
from primitive import divide, multiply


MODULUS = polynomial(4)
MUL = [[divide(multiply(x, y), MODULUS)[1] for y in range(16)] for x in range(16)]


def euler7(limit):
    triangle = sum(1 << (j*(j+1)//2) for j in range(isqrt(2*limit)+1))
    series = reduce(xor, (triangle << (2*j*(3*j-1))
                          for j in range(-isqrt(limit), isqrt(limit)+1)), 0)
    return [(series >> i) & 1 for i in range(limit+1)]


def expand(poly, gap, phase):
    result = poly.copy()
    for j in range(gap, len(poly)):
        result[j] ^= MUL[phase][result[j-gap]]
    return result


def descend(poly, gap, phase, bit, stats):
    direct = expand(poly, gap, phase)[bit::2]
    child = poly[bit::2]
    if gap % 2 == 0:
        gap //= 2
        stats["even"] += 1
    else:
        other = poly[1-bit::2]
        shift = (gap+1)//2-bit
        wrong = child.copy()
        missing = child.copy()
        for i in range(shift, len(child)):
            child[i] ^= MUL[phase][other[i-shift]]
        for i in range(gap//2, len(wrong)):
            wrong[i] ^= MUL[phase][other[i-gap//2]]
        square = MUL[phase][phase]
        stats["wrong phase"] += expand(child, gap, phase) != direct
        stats["dropped carry"] += expand(wrong, gap, square) != direct
        stats["missing term"] += expand(missing, gap, square) != direct
        phase = square
        stats["odd"] += 1
    assert expand(child, gap, phase) == direct
    return child, gap, phase


def sections():
    stats = Counter()
    for gap in range(1, 13):
        states = [(euler7(255), gap, 2)]
        for _ in range(7):
            states = [descend(*state, bit, stats) for state in states for bit in (0, 1)]
    assert all(stats[k] for k in ("wrong phase", "dropped carry", "missing term"))
    modulus = polynomial(22)
    assert len({power(2**j, modulus) for j in range(22)}) == 22
    assert power(2**22, modulus) == 2
    print("sections", dict(stats))


def clear_denominators(section, gaps, b, stats):
    numer = section.copy()
    factors = []
    for gap in gaps:
        common = min(gap & -gap, 2**b)
        stride = gap//common
        phase = power(2**b//common, MODULUS)
        factors.append((stride, phase))
        for j in range(len(section)-1, stride-1, -1):
            numer[j] ^= MUL[phase][numer[j-stride]]
    lengths = prod(1+(len(section)-1)//stride for stride, _ in factors)
    full_count = sum(map(bool, section))
    numerator_count = sum(map(bool, numer))
    assert full_count <= lengths*numerator_count
    stats["amplification"] += full_count > numerator_count
    if lengths == 1:
        assert numer == section
        stats["inactive"] += 1
    for stride, phase in factors:
        numer = expand(numer, stride, phase)
    assert numer == section


def fibers(h):
    span = 8
    gaps = [20*(9+r) for r in range(h)]
    high = 5+20*(span-1)+3*max(gaps)
    max_norm = 24*high+7
    norms = Counter(4*x*x+3*y*y for x in range(1, isqrt(max_norm//4)+1)
                    for y in range(1, isqrt((max_norm-4*x*x)//3)+1))
    tags = terms(4)
    euler = euler7(high)
    # Only the first row omits its terminal coefficient.
    rows = []
    for r, gap in enumerate(gaps):
        if r == 0:
            numerator = [0]*gap+euler[:-gap]
        else:
            numerator = [tags[4*r]*value for value in euler]
        rows.append(expand(numerator, gap, 2))
    stats = Counter()
    counts = Counter()
    for origin in product(range(span), repeat=h):
        if min(origin):
            continue
        stats["lines"] += 1
        indices = [5+20*a+3*g for a, g in zip(origin, gaps)]
        last = max(indices)
        offsets = [last-index for index in indices]
        combined = [0]*(last+20*(span-1-max(origin))+1)
        for row, offset in zip(rows, offsets):
            for j in range(offset, len(combined)):
                combined[j] ^= row[j-offset]
        seen = [set() for _ in range(13)]
        by_residue = Counter()
        for advance in range(span-max(origin)):
            terminal = last+20*advance
            assert terminal == max(index+20*advance for index in indices)
            expected = 0
            for r, (index, gap) in enumerate(zip(indices, gaps)):
                for j in range(4):
                    if norms[24*(index+20*advance-j*gap)+7] % 2:
                        expected ^= tags[4*r+j]
            assert combined[terminal] == expected
            stats["tuples"] += 1
            stats["nonzero"] += bool(expected)
            previous = len(combined)
            for b in range(13):
                step = 2**b
                residue = terminal % step
                seen[b].add(residue)
                section = combined[residue:terminal+1:step]
                count = sum(map(bool, section))
                if not advance:
                    clear_denominators(section, gaps, b, stats)
                assert count <= previous
                previous = count
                if expected:
                    for limit in (1, 2, 4):
                        if count <= limit:
                            by_residue[b, residue, limit] += 1
                            assert by_residue[b, residue, limit] <= limit
                            counts[b, limit] += 1
        for b, residues in enumerate(seen):
            assert len(residues) <= 2**max(0, b-2)
            stats["residue changes"] += len(residues) > 1
    assert stats["amplification"] and stats["inactive"]
    assert stats["residue changes"] and stats["lines"] == span**h-(span-1)**h
    assert stats["tuples"] == span**h
    for (b, limit), count in counts.items():
        assert count <= stats["lines"]*limit*2**max(0, b-2)
    print("group", h, dict(stats), "sparse counts by depth, R=1", [counts[b, 1] for b in range(13)])


def physical():
    d = 117_521_799
    depth = d-2+K_BITS-67-4-60
    assert 4+67+depth-(d-2)-K_BITS == -60
    assert 4+67+8*27+155-K_BITS < -124
    assert K_BITS-32 >= 128 and 2*2**(-124) < 2**(-122)
    assert 365*86400*320*10**9*8 < 2**67
    print("simultaneous depth", depth, "days at one bit per entry", 2**67/(86400*320*10**9*8))


if __name__ == "__main__":
    sections()
    fibers(2)
    fibers(3)
    physical()
