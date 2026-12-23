"""Exact parity of the palindrome counts by residue, with a full-path cross-check."""
import json
from pathlib import Path
import sys
from verify import START, advance, require

HEIGHTS = (166096402, 332192808)


def reduce_poly(a, modulus):
    while a.bit_length() >= modulus.bit_length():
        a ^= modulus << (a.bit_length()-modulus.bit_length())
    return a


def power_of_x(n, modulus):
    """Coefficient bits of x^n modulo the computed annihilating relation."""
    value = 1
    for b in bin(n)[2:]:
        square = 0
        for j in range(value.bit_length()):
            if value >> j & 1:
                square |= 1 << (2*j)
        value = reduce_poly(square << int(b), modulus)
    return value


def projective_columns(q):
    # One step appends two signs and removes the common norm multiplier 4.
    # Opposite vectors have the same quadratic index.
    inverse = pow(2, -1, q)
    states = [START]
    location = {START: 0}
    columns = []
    for v in states:
        mask = 0
        for s in (1, -1):
            left = advance(v, s)
            for t in (1, -1):
                end = advance(left, t)
                w = tuple(a*inverse%q for a in end)
                w = min(w, tuple(-a%q for a in w))
                if w not in location:
                    location[w] = len(states)
                    states.append(w)
                mask ^= 1 << location[w]
        columns.append(mask)
    return states, columns


def apply(columns, bits):
    updated = 0
    while bits:
        j = bits.bit_length()-1
        updated ^= columns[j]
        bits ^= 1 << j
    return updated


def relation(columns):
    # Eliminate entire state vectors, not just their projected observations.
    orbit = []
    pivots = {}
    v = 1
    while True:
        reduced = v
        poly = 1 << len(orbit)
        while reduced:
            high = reduced.bit_length()-1
            if high not in pivots:
                break
            row, combo = pivots[high]
            reduced ^= row
            poly ^= combo
        if not reduced:
            residual = v
            for i, column in enumerate(orbit):
                if poly >> i & 1:
                    residual ^= column
            require(not residual, "state relation failure")
            return poly, orbit
        pivots[high] = reduced, poly
        orbit.append(v)
        v = apply(columns, v)


def project(q, states, orbit, poly, h):
    coeff = power_of_x(h//2, poly)
    bits = 0
    for i, column in enumerate(orbit):
        if coeff >> i & 1:
            bits ^= column
    out = 0
    scale = pow(2, h-3, q)
    while bits:
        j = bits.bit_length()-1
        a, b, c, d = states[j]
        numerator = (a+b)**2 + 4*c*(a+b) - 4*c*c + 8*d*(a-b)
        out ^= 1 << (scale*numerator%q)
        bits ^= 1 << j
    return [r for r in range(q) if out >> r & 1]


def signed_step(q, current):
    next_states = set()
    for a, b, c, d in current:
        p = (a+2*d)%q
        r = (a-2*d)%q
        for point in ((p, r, b, c), (r, p, b, c)):
            if point in next_states:
                next_states.remove(point)
            else:
                next_states.add(point)
    return frozenset(next_states)


def direct(q):
    # Unscaled, signed words, one letter at a time. Detect an exact repeated
    # subset of reachable states. This avoids matrices and the quadratic index.
    seen = {}
    current = frozenset([START])
    masks = []
    while current not in seen:
        seen[current] = len(masks)
        value = 0
        for a, *_ in current:
            value ^= 1 << a
        masks.append(value)
        current = signed_step(q, current)
    start = seen[current]
    period = len(masks)-start
    rows = []
    for h in HEIGHTS:
        mask = masks[start+(2*h-start)%period]
        rows.append([r for r in range(q) if mask >> r & 1])
    return rows, start, period


def direct_initial(q, degree):
    # For longer periods, recompute every scalar initial value of the
    # recurrence with unrestricted words, scaled by 4^(-i) after 4i steps.
    current = frozenset([START])
    initial = []
    for i in range(degree):
        if i:
            for _ in range(4):
                current = signed_step(q, current)
        value = 0
        scale = pow(4, -i, q)
        for a, *_ in current:
            value ^= 1 << (a*scale%q)
        initial.append(value)
    return initial


def evaluate_initial(q, poly, initial, h):
    coeff = power_of_x(h//2, poly)
    value = 0
    for i, mask in enumerate(initial):
        if coeff >> i & 1:
            value ^= mask
    return sorted(r*pow(2, h, q)%q for r in range(q) if value >> r & 1)


def check():
    rows = []
    for q in (3, 5, 7, 9, 11, 13, 17, 19, 23, 29, 31):
        states, columns = projective_columns(q)
        poly, orbit = relation(columns)
        answers = [project(q, states, orbit, poly, h) for h in HEIGHTS]
        row = dict(modulus=q, states=len(states), degree=len(orbit),
                   relation=hex(poly), odd_residues=answers)
        if q <= 13:
            observed, start, period = direct(q)
            require(observed == answers, "direct periodicity disagrees")
            row.update(full_start=start, full_period=period)
        else:
            initial = direct_initial(q, len(orbit))
            observed = [evaluate_initial(q, poly, initial, h) for h in HEIGHTS]
            require(observed == answers, "direct initial values disagree")
        rows.append(row)
    return dict(heights=list(HEIGHTS), projections=rows)


if __name__ == "__main__":
    results = check()
    record = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with record.open("x") as out:
            json.dump(results, out, indent=2)
            out.write("\n")
    require(json.loads(record.read_bytes()) == results, "results changed")
    for row in results["projections"]:
        print(row["modulus"], row["degree"], row["odd_residues"], row.get("full_period"))
