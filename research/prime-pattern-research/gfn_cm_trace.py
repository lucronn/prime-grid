"""Census of reciprocal trace shifts, including irreducible quadratics."""

from collections import Counter
from math import prod

import numpy as np

from structure import primes_through


def fields(limit):
    primes = primes_through(limit)
    for m in range(16, limit+1, 4):
        if all((m*m+1) % q for q in primes if q <= m):
            yield m


def orbit(m):
    p = m*m+1
    factors = [q for q in primes_through(m) if m % q == 0]
    root = next(pow(g, m, p) for g in range(2, p)
                if all(pow(g, (p-1)//q, p) != 1 for q in factors))
    values = [1]
    for _ in range(1, m):
        values.append(values[-1]*root % p)
    assert len(set(values)) == m and values[-1]*root % p == 1
    return values


def squares(p):
    table = np.zeros(p, dtype=np.uint8)
    for start in range(1, (p+1)//2, 65536):
        x = np.arange(start, min(start+65536, (p+1)//2), dtype=np.int64)
        table[x*x % p] = 1
    mask = int.from_bytes(np.packbits(table, bitorder="little"), "little")
    assert mask.bit_count() == (p-1)//2
    return memoryview(table), mask


def shifts(p, residues, points, holes, *, nonzero_only=False):
    """Bit c survives iff each c-t has the required character, or an allowed zero."""
    full = (1 << p)-1
    positive = negative = full-1 if nonzero_only else full
    for t in points:
        shifted = (residues << t) | (residues >> (p-t))
        zero = 1 << t
        if holes:
            positive &= shifted | zero
            negative &= ~shifted
        else:
            positive &= shifted
            negative &= ~(shifted | zero)
        if positive == negative == 0:
            break
    assert not positive & negative
    result = {}
    for mask, sign in [(positive, 1), (negative, -1)]:
        while mask:
            bit = mask & -mask
            result[bit.bit_length()-1] = sign
            mask -= bit
    return result


def trace_polynomial(c, p, d, fixed):
    """Value and derivative of D_d or (X²−4) U_(d−1)(X/2)."""
    prev, value = (0, 1) if fixed else (2, c)
    dprev, deriv = (0, 0) if fixed else (0, 1)
    for _ in range(1, d):
        dprev, deriv = deriv, (value+c*deriv-dprev) % p
        prev, value = value, (c*value-prev) % p
    if fixed:
        deriv = (2*c*value+(c*c-4)*deriv) % p
        value = (c*c-4)*value % p
    return value, deriv


def literal(p, z_values, h, scale):
    answer = {}
    for c in range(p):
        values = {pow((z*z-c*scale*z+h) % p, (p-1)//2, p) for z in z_values}
        values.discard(0)
        if len(values) == 1:
            answer[c] = 1 if values == {1} else -1
    return answer


def check_branches(m, table, z_values):
    p = m*m+1
    for eta in (0, 1):
        xs = [x for x in range(2, p-1)
              if not table[x] and table[x-1] == eta and table[x+1] != eta]
        assert len(xs) == m*m//8
        assert {pow(x, m, p) for x in xs} == set(z_values)


def census(m):
    p, d = m*m+1, m//4
    table, residues = squares(p)
    values = orbit(m)
    z_values = values[1::2]
    # No nonzero strict positive column implies that both actual branches cover Z.
    assert not shifts(p, residues, z_values, False, nonzero_only=True)
    if m <= 40:
        check_branches(m, table, z_values)
    count = Counter(fields=1, nodes=m//2, representatives=2*(p-2),
                    expanded=2*d*(p-2), repeated=4)
    rows = []
    for fixed in (False, True):
        scale = values[int(fixed)]
        h = scale*scale % p
        assert table[scale] and pow(h, d, p) == (p-1 if fixed else 1)
        traces = list(dict.fromkeys((w+pow(w, -1, p)) % p
                                    for w in values[0 if fixed else 1::2]))
        assert len(traces) == d+int(fixed)
        assert (2 in traces) == (p-2 in traces) == fixed
        hits = shifts(p, residues, traces, True)
        if m <= 24:
            assert hits == literal(p, z_values, h, scale)
        assert hits[2] == hits[p-2] == 1
        bins = [0]*4
        for c, sign in hits.items():
            value, deriv = trace_polynomial(c, p, d, fixed)
            hole = c in traces
            assert (value == 0) == hole
            regular = [t for t in traces if t != c]
            reduced = (deriv if hole else value)
            assert reduced == prod((c-t) % p for t in regular) % p
            assert 2*table[reduced]-1 == sign**len(regular)
            assert all(2*table[(c-t) % p]-1 == sign for t in regular)
            if c in (2, p-2):
                continue
            split = table[(c*c-4) % p]
            assert not fixed or split
            index = 2*(1-split)+int(sign == -1)
            bins[index] += 1
            count["holes"] += hole
            count["expanded_holes"] += d*hole
            count["hits"] += 1
            count["expanded_hits"] += d
            key = ("split" if split else "nonsplit")+("+" if sign > 0 else "-")
            count[key] += 1
            count["expanded_"+key] += d
        rows.append(tuple(bins))
    return count, rows


def run():
    old, new = Counter(), Counter()
    for m in fields(1200):
        count, rows = census(m)
        if count["hits"]:
            print(m, rows, "holes", count["holes"])
        (old if m <= 436 else new).update(count)
    assert old["fields"] == 31 and old["representatives"] == 3616066
    assert old["expanded"] == 290902200
    keys = ["split+", "split-", "nonsplit+", "nonsplit-"]
    assert [old[k] for k in keys] == [44, 48, 18, 24]
    assert [old["expanded_"+k] for k in keys] == [227, 247, 102, 118]
    print("Through 436", dict(old))
    print("Transfer", dict(new))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact sign checks")
    run()
