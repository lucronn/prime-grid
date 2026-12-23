"""Ranks inside the genuinely one-sided first binary division."""
from collections import Counter

from quadratic_line_radius_strip_singular_grid_cmbilateral import (
    conjugate, order, product, root,
)
from quadratic_line_radius_strip_singular_grid_cmcycle import determinant, graph
from quadratic_line_radius_strip_singular_grid_cmdyadic import multiply
from quadratic_line_radius_strip_singular_grid_cmmixed import section
from quadratic_line_radius_strip_singular_grid_cmslope import translate


def positive(count, bits):
    """Elementary symmetric recursion, retaining relative digits at each degree."""
    mask = (1 << bits)-1
    coeff = [1]+[0]*count
    for i in range((count+1)//2+bits//2):
        unit = root(i % 32)
        norm = product(unit, conjugate(unit))[0]
        for j in range(min(count, 2*i+2), 0, -1):
            delay = 2*i+1+order(j-1)-order(j)
            if delay < bits:
                coeff[j] ^= multiply(coeff[j-1], unit[1] << delay, mask)
            if j >= 2:
                delay = 4*i+2+order(j-2)-order(j)
                if delay < bits:
                    coeff[j] ^= multiply(coeff[j-2], norm << delay, mask)
    assert all(x & 1 for x in coeff)
    return coeff


def mixed(coeff, a, bits):
    total = 0
    for p in range(1, 4*a+2, 2):
        q = 4*a+1-p
        delay = order(p)+order(q)-2*a*(2*a+1)
        if delay < bits:
            total ^= multiply(coeff[p] << delay, coeff[q], (1 << bits)-1)
    return total


def inverse_units(coeff, last, bits):
    """Coefficients of the reciprocal of C(t/z), about its constant term."""
    mask = (1 << bits)-1
    result = [1]
    for i in range(1, last+1):
        value = 0
        for j in range(1, i+1):
            delay = order(j)-j
            if delay >= bits:
                break
            value ^= multiply(result[i-j], coeff[j] << delay, mask)
        result.append(value)
    return result


def check():
    counts = Counter()
    coeff = positive(176, 24)
    frozen = [1]*len(coeff)
    columns = list(map(translate, determinant(graph(5))))
    for j, poly in enumerate(columns):
        if order(j) >= 64:
            break
        width = min(24, 64-order(j))
        assert poly >> order(j) & ((1 << width)-1) == coeff[j] & ((1 << width)-1)
        counts["cone columns"] += 1

    for b in (2, 4, 8, 12):
        start = b+int(b % 3 == 2)
        rows = [start+6*i for i in range(b)]
        target = 2*rows[-1]+3*((b+5)//6)
        assert 2*(target-2*rows[-1]+1) >= b
        inverse = inverse_units(coeff, target, b)
        actual = [mixed(coeff, a, 2*b) for a in rows]
        constant = [mixed(frozen, a, 2*b) for a in rows]
        assert all(inverse[target-2*a] & 1 for a in rows)
        assert sum(inverse[target-2*start-2*i] & 1 for i in range(3)) == 2
        counts["missed leads at step one"] += 1
        assert len(set(constant)) == 1
        counts["minimum inverse order"] += b
        for residue in (0, 1):
            layer = [section(p, residue, 2) for p in actual]
            joined = [multiply(x, inverse[target-2*a], (1 << b)-1)
                      for x, a in zip(layer, rows)]
            for j in range(b):
                assert (layer[0] & -layer[0]) == 1 << j
                assert (joined[0] & -joined[0]) == 1 << j
                counts["pivots"] += 1
                counts["product pivots"] += 1
                layer = [x ^ y for x, y in zip(layer, layer[1:])]
                joined = [x ^ y for x, y in zip(joined, joined[1:])]
            counts["constant-rank failures"] += 1
    print("Positive first division", dict(counts))

    target = 166490646
    b = target//14
    last = b+6*(b-1)
    assert b % 3 == 0 and target-2*last == 12
    print("Size, first/last a, first/last reciprocal, matrix bits",
          b, b, last, target-2*b, target-2*last, b*b)
    b = 2*(target+12)//29
    last = b+6*(b-1)
    assert (target-2*b) % 3 != 2 and 2*(target-2*last+1) >= b
    print("Joined size, first/last a, first/last reciprocal, matrix bits",
          b, b, last, target-2*b, target-2*last, b*b)


if __name__ == "__main__":
    check()
