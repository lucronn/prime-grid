"""Joint sparse squares for the sixteen-word B terminal. Offline arithmetic only."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations, product
from math import prod
from pathlib import Path
from random import Random
from typing import NamedTuple

from flint import fmpz
import numpy as np

from gfn_discovery_parity_grid import PRIMES, VARIABLE
from gfn_family_octet import DIGEST, ORDER, PREFIX, R, TOTAL
from gfn_family_power import CORE


class Gate(NamedTuple):
    left: tuple
    right: tuple
    column: tuple


def center(x, q):
    return (x+q//2) % q-q//2


def root(x, q):
    x %= q
    value = int(fmpz(x).sqrtmod(q))
    assert value*value % q == x
    return value


def options(w, q):
    # Use a different end of the field from the separate ascending-node replay.
    u = next(k for k in range(257, 0, -1) if pow(k**4-w*w, q//2, q) == 1)
    choices = {"old": None, "distinct": u}
    if pow(w, q//2, q) == 1:
        choices["plus"] = root(w, q)
        choices["minus"] = root(-w, q)
    return choices


def block(q, w, i, u):
    """Emit squares in the two sibling outputs for the group X^i times F(X^4)."""
    a, b, c, d = range(i, 16, 4)
    # Child coordinates live at offsets 0 and 8, with X^8 = w and -w.
    def column(hp, hm, lp, lm):
        values = []
        for offset, v, h, l in ((0, w, hp, lp), (8, -w, hm, lm)):
            values.append((offset+2*i, h % q))
            values.append((offset+(2*i+4) % 8, l*(v if i >= 2 else 1) % q))
        return tuple((k, value) for k, value in values if value)

    if u is None:
        for positive, v in ((True, w), (False, -w)):
            x, y = (a, c, v % q), (b, d, v % q)
            yield Gate(x, x, column(positive, not positive, 0, 0))
            yield Gate(y, y, column(v*positive, v*(not positive), 0, 0))
            yield Gate(x, y, column(0, 0, 2*positive, 2*(not positive)))
        return

    z = w*pow(u, -2, q) % q
    inverse = pow(z, -1, q)
    # In coordinates (a, ub, wc, uwd) the two discriminants are z²−1 and its rescaling.
    t = root(z*z-1, q)
    g = [(a, c, w*(-z+sign*t) % q) for sign in (1, -1)]
    h = [(b, d, w*inverse*(-1+sign*t*root(-1, q)) % q) for sign in (1, -1)]
    yield Gate(*g, column(1, 1, 0, 0))
    yield Gate(*h, column(w, -w, 0, 0))
    # L, M and N without the common u or w factors.
    yield Gate((a, c, w), (b, d, w), column(-u*(z+1), -u*(z-1), 2, 0))
    yield Gate((a, b, u), (c, d, u), column(w*(z+1), w*(z-1), 0, -2*w*pow(u, -1, q)))
    yield Gate((a, d, u*w % q), (b, c, w*pow(u, -1, q) % q),
               column(u*(z+1), u*(z-1), 0, 2))


def between(w, q):
    for offset, v in ((0, w), (8, -w)):
        for i, j in combinations(range(8), 2):
            if i % 4 == j % 4:
                continue
            x, y = (i, i+8, v % q), (j, j+8, v % q)
            coeff = 2*(v if i+j >= 8 else 1) % q
            yield Gate(x, y, ((offset+(i+j) % 8, coeff),))


def joined(column, inverse, q):
    pair = {}
    for j, value in column:
        k = j % 8
        pair[k] = (pair.get(k, 0)+value) % q
        pair[k+8] = (pair.get(k+8, 0)+(value if j < 8 else -value)*inverse) % q
    return tuple(sorted((j, v) for j, v in pair.items() if v))


def projective(column, q):
    scale = pow(column[0][1], -1, q)
    return tuple((i, h*scale % q) for i, h in column)


def nonaxis(gates, w, q):
    inverse = pow(w, -1, q)
    vectors = (joined(g.column, inverse, q) for g in gates)
    return {projective(v, q) for v in vectors if len(v) > 1}


def mixer_floor(columns):
    """Transposed additions followed by a bound on the number of free MACs."""
    parts = [1 << i for i in range(16)]
    for vector in columns:
        merged = 0
        for i, _ in vector:
            merged |= parts[i]
        for j in range(16):
            if merged >> j & 1:
                parts[j] = merged
    return len(columns)+len(set(parts))-16


def pricing(choices, extra, floor, wide):
    changed = [i for i, kind in enumerate(choices) if kind != "old"]
    regular = choices.count("distinct")
    count = len(changed)
    assert extra == 4*(count+regular)
    # Relative to the exact same four cross-products per child and group pair.
    # If group 0 changes, waive both x4 preweights even if one is still needed.
    obsolete = 2*(2+wide) if 0 in changed else 0
    savings = count*wide+obsolete
    # Extra raw encodes at fixed input scales, plus one sum and one decode per direction.
    fixed = (extra+4*regular+2*(count-regular))*(1+wide)-savings
    # Same comparison with free rescaling of the four input encodings in each group.
    rescaled = (extra+4*regular)*(1+wide)-savings
    # Each changed parity of the group index couples a pair of parent joins.
    touched = len({i % 2 for i in changed})
    active_floor = floor-(8-2*touched)
    mix_delta = active_floor-8*touched
    return fixed, rescaled, fixed+mix_delta, rescaled+mix_delta


def encode(y, h, q):
    h = center(h, q)
    slope = (R*R*h+q//2)//q
    low = center(slope, R)
    high = (slope-low)//R
    return center(y*high+(y*low+R//2)//R, R)


def read_forms(data, forms, q):
    @cache
    def encoded(i, h):
        return encode(data[i], h, q)

    values = {}
    for i, j, h in forms:
        # A sign flip in a torus add is free. Either tie choice remains within the error bound.
        total = center(encoded(i, 1)+encoded(j, h), R)
        v = (q*total+R//2)//R
        assert v == center(data[i]+h*data[j], q)
        values[i, j, h] = v
    return values


def apply(gates, values, q):
    dots = [0]*16
    for left, right, column in gates:
        v = values[left]*values[right]
        low = center(v*(q-2), R)
        result, remainder = divmod(v+q*low, R)
        assert not remainder and abs(result) < R//2
        for i, c in column:
            dots[i] += result*c
    return [x % q for x in dots]


def combine(words, w, q):
    inverse = pow(w, -1, q)
    return ([(words[i]+words[i+8]) % q for i in range(8)] +
            [(words[i]-words[i+8])*inverse % q for i in range(8)])


def direct(data, w, q):
    """Direct reduced square by FLINT polynomial multiplication outside the circuit."""
    from flint import nmod_poly

    poly = nmod_poly(data, q)
    square = poly*poly
    return [(int(square[i])+w*w*int(square[i+16])) % q for i in range(16)]


def check_formulas(q, w, circuits, forms, probes, rng, totals):
    for data in probes:
        values = read_forms(data, forms, q)
        expected = [2*y*pow(R, -1, q) % q for y in direct(data, w, q)]
        for gates in circuits.values():
            assert combine(apply(gates, values, q), w, q) == expected
    totals["basis and pair probes"] += len(circuits)*len(probes)
    # Test the exact input interval, both extreme index twists and the reversed split.
    g = w
    for shift in (0, 1, ORDER//8-1):
        unit = pow(g, shift, q)
        actual = w*pow(unit, 8, q) % q
        data = [rng.randrange(-R//2, R//2) for _ in range(16)]
        data[shift % 16] = -R//2
        data[15-shift % 16] = R//2-1
        raw = direct(data, actual, q)
        for reverse in (False, True):
            original = data[8:]+data[:8] if reverse else data
            # Swapping halves gives X^8 times f, divided by w² when the upper half
            # carries 1/w². Its square introduces the global 1/w² factor.
            argument = [center(x*pow(unit, i, q)*(pow(actual, -2, q) if reverse and i >= 8 else 1), q)
                        for i, x in enumerate(original)]
            if not reverse and not shift:
                argument = data
            values = read_forms(argument, forms, q)
            scale = (pow(actual, -2, q) if reverse else 1)*2*pow(R, -1, q)
            expected = [x*pow(unit, i, q)*scale % q for i, x in enumerate(raw)]
            for name, gates in circuits.items():
                mixed = apply(gates, values, q)
                assert combine(mixed, w, q) == expected
                assert combine(mixed, -w, q) != expected
                if name != "old":
                    damaged = mixed.copy()
                    damaged[0] += 1
                    assert combine(damaged, w, q) != expected
                    totals["coefficient faults"] += 1
                totals["dense orientation and inverse sign checks"] += 1


def audit():
    rng = Random(20261223068)
    units = [[int(i == j) for i in range(16)] for j in range(16)]
    probes = units+[[x+y for x, y in zip(a, b)] for a, b in combinations(units, 2)]
    totals, prices = Counter(), {}
    optimistic = []
    for q in PRIMES:
        seed = next(t for t in range(2, 128) if pow(t, q//2, q) == q-1)
        g = pow(seed, (q-1)//ORDER, q)
        assert pow(g, ORDER//2, q) == q-1
        field = []
        for exponent in (1, 3, 5, 7):
            w = pow(g, exponent, q)
            modes = options(w, q)
            outer = list(between(w, q))
            assert len(outer) == 48 and mixer_floor(nonaxis(outer, w, q)) == 8
            base = {v for gate in outer for v in gate[:2]}
            assert len(base) == 16
            variants = [{kind: list(block(q, w, i, u)) for kind, u in modes.items()} for i in range(4)]
            circuits = {k: outer+sum((row[k] for row in variants), []) for k in modes}
            forms = {v for gates in circuits.values() for gate in gates for v in gate[:2]}
            check_formulas(q, w, circuits, forms, probes, rng, totals)
            test = [rng.randrange(-R//2, R//2) for _ in range(16)]
            values = read_forms(test, forms, q)
            expect = [2*y*pow(R, -1, q) % q for y in direct(test, w, q)]
            cross = apply(outer, values, q)
            extra = [{kind: len({v for gate in gates for v in gate[:2]}-base)
                      for kind, gates in row.items()} for row in variants]
            parts = [{kind: (apply(gates, values, q), nonaxis(gates, w, q))
                      for kind, gates in row.items()} for row in variants]
            common = nonaxis(outer, w, q)
            for choices in product(modes, repeat=4):
                used = 4-choices.count("old")
                rows, columns = zip(*(parts[i][k] for i, k in enumerate(choices)))
                mixed = [sum(row) % q for row in zip(cross, *rows)]
                assert combine(mixed, w, q) == expect
                totals["all schedules"] += 1
                if not used:
                    continue
                directions = sum(extra[i][k] for i, k in enumerate(choices))
                floor = mixer_floor(common.union(*columns))
                row = tuple(value for wide in (1, 2) for value in pricing(choices, directions, floor, wide))
                key = (len(modes), used)
                if key in prices:
                    prices[key] = tuple(map(min, zip(prices[key], row)))
                else:
                    prices[key] = row
                assert min(row[0], row[1], row[2], row[4], row[5], row[6]) > 0
                # Free row scales plus arbitrary reconstruction can only suggest a gain here.
                for wide, loose in ((1, row[3]), (2, row[7])):
                    if loose < 0:
                        assert used == 1 and choices[0] in ("plus", "minus")
                        assert loose+2*(1+wide) > 0   # At least two extra encodes.
                        assert loose+2*(2+wide) > 0   # Or match the untwisted ordinary control.
                        totals[f"optimistic negative at wide {wide}"] += 1
                if used == 4:
                    field.append(row)
        assert field
        totals["fields with square w"] += int(len(modes) == 4)
        optimistic.append(tuple(map(min, zip(*field))))
    for k, v in sorted(totals.items()):
        print(k, v)
    for key, result in sorted(prices.items()):
        print("Variants, changed groups, minima", *key, *result)
    return np.asarray(optimistic, dtype=np.int32)


def inventory(prices, path):
    flexible = np.array([int((q-1) % (2*ORDER) == 0) for q in PRIMES])
    split = np.array([int((q-1) % (8*ORDER) == 0) for q in PRIMES])
    assert sum(flexible) == 37 and sum(split) == 7 and not split[:6].any()
    same = [j for j, q in enumerate(VARIABLE) if CORE % q == 0]
    assert len(same) == 5 and prod(VARIABLE[i] for i in same) == CORE
    fixed = prices[:6].sum(axis=0)
    variable = prices[6:]
    print("Square w in fixed six, on line", flexible[:6].sum(),
          flexible[:6].sum()+flexible[6:][same].sum())
    print("Eighth-root fields on line", split[6:][same].sum())
    print("Eighth-root fields on d=484 fixture", split[6:][[0, 1, 10, 16, 21]].sum())
    print("Line price changes for eleven parents", fixed+variable[same].sum(axis=0))
    print("Full-stage products before and after", 72*11*(ORDER//4), 68*11*(ORDER//4))
    if path is None:
        return
    rows = np.memmap(path, mode="r", dtype="<u2", shape=(TOTAL, 6))
    assert path.stat().st_size == TOTAL*12 and sha256(rows).hexdigest() == DIGEST
    for size in (PREFIX, TOTAL):
        frequency = Counter()
        slots = Counter()
        for start in range(0, size, 65536):
            positions = rows[start:min(start+65536, size), 1:]
            counts = flexible[:6].sum()+flexible[6:][positions].sum(axis=1)
            frequency.update(dict(enumerate(map(int, np.bincount(counts)))))
            eligible = split[6:][positions].sum(axis=1)
            slots.update(dict(enumerate(map(int, np.bincount(eligible)))))
        assert frequency.total() == size
        print("List and fields allowing repeated factors", size, sorted((+frequency).items()))
        print("Mean square-w fields", sum(k*v for k, v in frequency.items())/size)
        assert slots.total() == size
        print("List and fields allowing full untwist", size, sorted((+slots).items()))
        for descending in (False, True):
            quota, total = 1_582_313, 0
            for k in sorted(slots, reverse=descending):
                taken = min(slots[k], quota)
                total += k*taken
                quota -= taken
            assert quota == 0
            print("Filled-list slots", "upper" if descending else "lower", total, total/(11*1_582_313))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rows", type=Path, help="Public records from gfn_family_repartition_inputs.py")
    inventory(audit(), parser.parse_args().rows)
