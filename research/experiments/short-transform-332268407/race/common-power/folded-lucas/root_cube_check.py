"""Exact integer checks for the block Cauchy inequality and translated roots."""

from collections import Counter
from itertools import product
from math import isqrt, prod


def labels(p, frequency, offset):
    def sign(t):
        residue = (frequency*t+offset) % p
        return 1 if 4*min(residue, p-residue) < p else -1

    values = [sign(t) for t in range(p)]
    fibers = [[] for _ in range(p)]
    for t in range(p):
        fibers[t*t % p].append(t)
    signal = [sum(values[t] for t in group) for group in fibers]+[0]
    assert len(signal) == p+1 and max(map(abs, signal)) <= 2
    return values, fibers, signal


def phase_tables(p, blocks):
    """Each phase is i to a nonlinear function omitting its own block."""
    tables = []
    for j, (stride, size) in enumerate(blocks):
        table = []
        for x in range(p+1):
            u = x-((x//stride) % size)*stride
            table.append(((u*(2*j+3)) ^ (u*u >> 2) ^ u.bit_count()) % 4)
        tables.append(table)
    return tables


def averages(p, blocks, tables, signal, totals):
    """Sum over literal replacements, with and without the diagonal pairs."""
    counts = [0]*4
    distinct = [0]*4
    new_diagonal = 0
    by_delta = Counter()
    choices = [range(size) for _, size in blocks]
    signs = [(-1)**mask.bit_count() for mask in range(1 << len(blocks))]
    suffix = [sum(table[x] for table in tables[len(blocks):]) for x in range(p+1)]
    for replacement in product(*choices):
        for x in range(p+1):
            corners = [x]
            differences = []
            for digit, (stride, size) in zip(replacement, blocks):
                differences.append(digit-(x//stride) % size)
                clear = ~((size-1)*stride)
                corners += [(y & clear)+digit*stride for y in corners]
            value = prod(signal[y] for y in corners)
            angle = sum(s*suffix[y] for s, y in zip(signs, corners)) % 4
            counts[angle] += value
            if differences and differences[-1] == 0 and all(differences[:-1]):
                assert angle == 0 and value >= 0
                new_diagonal += value
            if all(differences):
                distinct[angle] += value
                if len(blocks) == len(tables):
                    by_delta[tuple(differences)] += value
                    totals["off_diagonal_cubes"] += 1
                    totals["dummy_corners"] += p in corners
            totals["replacement_tuples"] += 1
    full = (counts[0]-counts[2], counts[1]-counts[3])
    off = (distinct[0]-distinct[2], distinct[1]-distinct[3])
    return full, off, new_diagonal, by_delta


def cauchy(p, blocks, values, signal, totals):
    tables = phase_tables(p, blocks)
    full, off, _, _ = averages(p, [], tables, signal, totals)
    direct = [0]*4
    for t, value in enumerate(values):
        direct[sum(table[t*t % p] for table in tables) % 4] += value
    assert full == off == (direct[0]-direct[2], direct[1]-direct[3])
    initial_norm = full[0]**2+full[1]**2
    denominator = p+1
    for j, (_, size) in enumerate(blocks, 1):
        step, restricted, diagonal, grouped = averages(p, blocks[:j], tables, signal, totals)
        assert step[1] == restricted[1] == 0 and step[0] >= 0
        assert (full[0]**2+full[1]**2)*size <= step[0]*denominator
        # The newest diagonal has mass at most 1/size and 2**j factors.
        assert diagonal <= denominator*2**(2**j)
        assert (off[0]**2+off[1]**2)*size <= (restricted[0]+diagonal)*denominator
        full, off = step, restricted
        denominator *= size
        totals["cauchy_steps"] += 1
    assert initial_norm**(2**(len(blocks)-1))*denominator <= full[0]*(p+1)**(2**len(blocks))
    assert sum(grouped.values()) == off[0]
    return grouped


def admissible(p, stride, size, delta):
    """Check the no-carry interval as a multiplicatively dilated field interval."""
    low, high = max(0, -delta), min(size, size-delta)
    multiplier = (p+1)//(stride*size)
    mask = [low*p <= size*(multiplier*x % p) < high*p for x in range(p)]
    for x, allowed in enumerate(mask):
        assert allowed == (0 <= (x//stride) % size+delta < size)
    return mask


def expand(p, blocks, values, fibers, signal, expected, totals):
    masks = [{d: admissible(p, stride, size, d)
              for d in range(1-size, size) if d} for stride, size in blocks]
    assert len(expected) == prod(len(table) for table in masks)
    for delta in product(*masks):
        shifts = [0]
        for d, (stride, _) in zip(delta, blocks):
            shifts += [a+stride*d for a in shifts]
        assert len({a % p for a in shifts}) == 2**len(blocks)
        allowed = [all(table[d][x] for d, table in zip(delta, masks)) for x in range(p)]
        # x=p is the dummy base. Its literal box product is already zero.
        literal = sum(prod(signal[x+a] for a in shifts)
                      for x in range(p) if allowed[x])
        assert literal == expected[delta]
        expanded = correction = 0
        # Generate the affine points by the first root, not by the base label.
        for root in range(p):
            x = root*root % p
            if not allowed[x]:
                continue
            assert all(0 <= x+a <= p for a in shifts)
            others = [fibers[(x+a) % p] for a in shifts[1:]]
            for remaining in product(*others):
                term = values[root]*prod(values[t] for t in remaining)
                expanded += term
                if p-x in shifts:
                    correction += term
                    totals["dummy_points"] += 1
                totals["affine_points"] += 1
        assert expanded-correction == literal
        assert abs(correction) <= 2**len(shifts)*len(shifts)
        totals["nonzero_corrections"] += correction != 0
        totals["difference_vectors"] += 1


def main():
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    totals = Counter()
    # (least bit, width) with unequal sizes, gaps and different block orders.
    for p, layout in (
        (7, [(0, 2)]),
        (31, [(0, 2), (2, 2)]),
        (79, [(2, 2), (0, 1)]),
        (127, [(0, 1), (2, 2), (5, 1)]),
        (191, [(4, 2), (0, 2), (2, 1)]),
        (383, [(0, 1), (3, 1), (2, 1), (5, 1)]),
    ):
        assert all(p % q for q in range(2, isqrt(p)+1))
        blocks = [(2**bit, 2**width) for bit, width in layout]
        occupied = 0
        for stride, size in blocks:
            assert (p+1) % (stride*size) == 0
            mask = stride*(size-1)
            assert not (occupied & mask)
            occupied |= mask
        assert occupied < p
        for frequency, offset in ((1, 0), (3, 1)):
            values, fibers, signal = labels(p, frequency, offset)
            grouped = cauchy(p, blocks, values, signal, totals)
            expand(p, blocks, values, fibers, signal, grouped, totals)
            totals["cases"] += 1
    assert totals["nonzero_corrections"] > 0
    print(dict(sorted(totals.items())))


if __name__ == "__main__":
    main()
