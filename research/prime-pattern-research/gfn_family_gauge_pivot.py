"""Move the one-root correction into a change of variable before each terminal square."""

from collections import Counter
from itertools import combinations_with_replacement, product
from random import Random

from flint import nmod_poly
import numpy as np

from gfn_family_gauge import K, LIMIT, PRIMES, R, center, errors, finish, leaf, next_peak, pair_sum, scaled
from gfn_family_gauge_repair import finish_bounds, incoming16
from gfn_family_gauge_witness import product as multiply, root


SLOTS = range(16)
PIVOTS = ((4, 12), (5, 12))
FIXED_PIVOTS = ((4, 12), (4, 12))


def source(i, reflected, r):
    return ((r - 1 - i) if reflected else (i - r)) % 16


def destination(i, reflected, r):
    return ((2 * r - 2 - i) if reflected else (i - 2 * r)) % 16


def exponent(i, reflected, r):
    if reflected:
        return -((2 * r + 38 - i) // 16)
    return (i - 2 * r + 8) // 16


def enumerate_orders():
    """Independently derive each output exponent by following every input monomial."""
    valid = [[], []]
    for reflected, r in product((False, True), range(17)):
        sign = -1 if reflected else 1
        terms = [set() for _ in SLOTS]
        for a, b in combinations_with_replacement(SLOTS, 2):
            turn, i = divmod(a + b, 16)
            wrap, j = divmod(source(a, reflected, r) + source(b, reflected, r), 16)
            # Divide by the factor y^turn of the original monomial.
            exp = sign * (wrap + (j >> 3)) - int(a < r) - int(b < r) - turn
            terms[i].add((j, exp))
        powers = [exponent(i, reflected, r) for i in SLOTS]
        for i in SLOTS:
            assert terms[i] == {(destination(i, reflected, r), powers[i])}
        for h in (0, 1):
            if all(e in (-2*h, -2*h-1) for e in powers):
                swap = [int(e == -2*h-1) for e in powers]
                assert swap == sorted(swap, reverse=True)
                valid[h].append((reflected, r, sum(swap)))

    best = []
    for h, options in enumerate(valid):
        assert all(flag == h for flag, _, _ in options)
        costs = [(16 - abs(a[2] - b[2]), a[1], b[1])
                 for a, b in combinations_with_replacement(options, 2)]
        minimum = min(c[0] for c in costs)
        best.append([(a, b) for lost, a, b in costs if lost == minimum])
        print("Orientation, legal (pivot, prefix of swapped outputs), like-type rows, best pairs",
              h, [(r, k) for _, r, k in options], minimum, best[-1])
    assert best == [[PIVOTS[0]], [PIVOTS[1]]]
    print("Distinct pivot thresholds", len(set(PIVOTS[0] + PIVOTS[1])))


def fixed_row(i, reflected, r):
    # Multiplying the seventh row by each signed root moves the low and
    # high answers to opposite positions. Only the old low one gains 1/y.
    j = destination(i, reflected, r)
    return j ^ 8 if reflected and (j & 7) == 7 else j


def verify_fixed_terms():
    """Inspect all 136 quadratic terms at each fixed d16 orientation."""
    for h, a in product((0, 1), (0, 1)):
        r = FIXED_PIVOTS[h][a]
        direction = 1 - 2 * h
        for i, j in combinations_with_replacement(SLOTS, 2):
            turn, k = divmod(i + j, 16)
            x, y = source(i, h, r), source(j, h, r)
            # Track powers of the signed square root at the two child
            # evaluations, including the high half of the incoming split.
            wrap, row = divmod((x & 7) + (y & 7), 8)
            extra = int(h and row == 7)
            degree = (x >> 3) + (y >> 3) + wrap + extra
            output = row + 8 * (degree & 1)
            gain = direction * ((degree + (degree & 1)) // 2) - int(i < r) - int(j < r)
            assert output == fixed_row(k, h, r) and gain - turn == -2 * h - a
    print("Fixed inverse monomial identities", 4 * 136)


def copy_counts():
    """Derive admissible base scales from the eight diagonal monomials."""
    for h, a in product((0, 1), (0, 1)):
        options = []
        for sign in (1, -1):
            # Octet split scales from direct or exchanged inputs with
            # independently available input factors 1 and 1/y.
            bases = (0, -1, -2) if sign == 1 else (-1, -2, -3)
            gain = 2 * (-2 * h - a) - int(sign == 1)
            targets = [gain + int(i >= 4) for i in range(8)]
            # Each odd target needs both copies. This uses all four
            # allowed sites, so an even target has no adjusted operand.
            copies = [t % 2 for t in targets]
            assert sum(copies) == 4
            base = [(t - sign * used) // 2 for t, used in zip(targets, copies, strict=True)]
            if any(e not in bases for e in base):
                continue
            uses = Counter()
            for i, j in combinations_with_replacement(range(8), 2):
                k = sign * (gain + (i + j >= 8) - base[i] - base[j])
                assert 0 <= k <= copies[i] + copies[j]
                uses[k] += 1
            options.append((sign, base, uses[1]))
        print("d15 orientation, d16 parity, solution and adjusted term count", h, a, options)
        assert len(options) == 1 and options[0][2] == 16 + 4 * h


def change_last_row(raw, v, w, q):
    """Replace row 7 using only the four high copies already used in each octet."""
    positive, negative = [], []
    for sign, values in ((1, positive), (-1, negative)):
        values.extend(center(v[i] + sign * w * v[i + 8], q) for i in range(8))
    dots = []
    for sign, values in ((1, positive), (-1, negative)):
        high = [multiply(q, sign * w, x, rounded=True) for x in values[4:]]
        dots.append(2 * sum(x * y for x, y in zip(values[:4], reversed(high), strict=True)))
    total = finish(dots[0] + dots[1], q)
    difference = finish(dots[0] - dots[1], q)
    raw[7] = total - q * (total // K)
    raw[15] = multiply(q, w, difference)


def verify_banks(pivots, output):
    # The physical group fixes h and the d16 parity a. A vector packs
    # both d17 children from each of two d15 nodes of the same parity.
    for address in (source, output):
        stores, loads = {}, set()
        for sub, h, a in product(SLOTS, (0, 1), (0, 1)):
            group = 2 * h + a
            for first in (0, 8):
                banks = set()
                for j in range(first, first + 8):
                    col = address(j, h, pivots[h][a])
                    vector = 68 * sub + 17 * group + col
                    for b, s in product((0, 1), (0, 1)):
                        lane = (sub * 16) + 8 * b + 4 * h + 2 * a + s
                        pos = 4 * vector + 2 * b + s
                        assert pos not in stores and pos < 4352
                        stores[pos] = lane, j
                        banks.add(pos % 32)
                assert len(banks) == 32
        for warp in range(8):
            for j in SLOTS:
                banks = set()
                for lane in range(32 * warp, 32 * warp + 32):
                    pos = 4 * (17 * (lane >> 2) + j) + (lane & 3)
                    original = (lane & 240) + 4 * (lane & 2) + ((lane & 12) >> 1) + (lane & 1)
                    target, i = stores[pos]
                    h, a = (original >> 2) & 1, (original >> 1) & 1
                    assert target == original and address(i, h, pivots[h][a]) == j
                    loads.add(pos)
                    banks.add(pos % 32)
                assert len(banks) == 32
        assert len(loads) == len(stores) == 4096
        print("Layout, slots, full vector and scalar bank sets", address.__name__, len(loads), 128, 128)


def orders(q, err, pivots_by_side, fixed=False):
    """Full-field d14 caps for ordinary and exceptional rows, before any d14 sign changes."""
    h = q // 2
    terminal = err[1 << 17:]
    reversed_group = (np.arange(len(terminal)) & 4) != 0
    residual = np.where(reversed_group, terminal[::-1], terminal)
    # Row j has 7-j wrapped terms, except for the modified reflected row 7.
    wrapped = (q * LIMIT + h * residual) // R
    assert 16 * h * int(wrapped.max()) + LIMIT * q < 1 << 63
    output = fixed_row if fixed else destination
    low = q + 2 * abs(q - K)
    peaks = {}
    node = np.arange(1 << 16)
    reflected = (node & 2) != 0
    pivots = np.array(pivots_by_side).ravel()[node % 4]
    weights16 = err[1 << 16:1 << 17]
    weights15 = err[1 << 15:1 << 16]
    oriented = np.where(np.arange(1 << 15) & 1, weights15, weights15[::-1])
    for i in SLOTS:
        slots = np.array([output(i, h0, r) for h0 in (0, 1) for r in pivots_by_side[h0]])
        rows = slots[node % 4]
        degree = np.repeat(rows & 7, 2)
        wrapped_terms = 7 - degree
        if fixed:
            wrapped_terms[reversed_group & (degree == 7)] = 8
        raw = (2 * h * ((8 - wrapped_terms) * h + wrapped_terms * wrapped) + LIMIT * q) // R
        assert raw.max() < LIMIT and raw.max() <= q + K
        high = q + pair_sum(scaled(raw, residual))
        cap = np.where(rows >= 8, high, low)
        assert cap.max() < LIMIT and cap.max() <= q + K
        swap = (node & 1) != 0 if fixed else i < 2 * pivots - 8 - reflected.astype(int)
        weight = np.where(swap, weights16, weights16[::-1])
        pad = scaled(cap, weight)
        for bit in (0, 1):
            weighted = swap != bit
            entry = q + pair_sum(np.where(weighted, pad, abs(q - K)))
            assert entry.max() < LIMIT
            bound = next_peak(q, entry, oriented)
            changed = i in (7, 15) if fixed else i in (0, 15)
            key = "boundary" if changed else "interior"
            peaks[key] = np.maximum(peaks.get(key, 0), bound)
    return peaks


def ranges(fixed):
    highest = Counter()
    failures = Counter()
    output = 0
    for q in PRIMES:
        err = errors(q)
        peaks = orders(q, err, FIXED_PIVOTS if fixed else PIVOTS, fixed)
        for key, bound in peaks.items():
            highest[key] = max(highest[key], int(bound.max()))
            failures[key] += int((bound >= LIMIT).sum())
        cap = np.maximum(peaks["boundary"], peaks["interior"])
        if cap.max() < LIMIT:
            peak, carry = finish_bounds(q, err, cap)
            highest["passing to d0"] = max(highest["passing to d0"], peak)
            output = max(output, carry)
        else:
            print("Uncertified field and group count", q, int((cap >= LIMIT).sum()))
    print("Highest bounds, failed groups, carry in passing fields", highest, failures, output)
    assert failures.total() == 0


def common():
    failed = Counter()
    worst = Counter()
    detailed = 0
    for q in PRIMES:
        err = errors(q)
        # A common cap for any j, either orientation, and both root signs.
        cap16 = int(incoming16(q, err).max())
        bound = q + 2 * max(abs(q - K), (cap16 * (q // 2) + R - 1) // R)
        high = bound + (q * LIMIT + bound * (q // 2)) // R
        if high < LIMIT:
            finish_bounds(q, err, np.full(1 << 14, high, dtype=np.int64))
            continue
        detailed += 1
        for r in range(5, 13):
            peaks = orders(q, err, ((r, r), (r, r)))
            cap = np.maximum(peaks["boundary"], peaks["interior"])
            worst[r] = max(worst[r], int(cap.max()))
            failed[r] += int((cap >= LIMIT).sum())
            if cap.max() < LIMIT:
                finish_bounds(q, err, cap)
    print("Common thresholds, detailed fields, uncertified groups, worst", detailed, failed, worst)


def local_square(q, slot, data, fixed, fault):
    h = slot & 1
    u = root(q, 15, slot)
    sides = []
    for a in (0, 1):
        r = (FIXED_PIVOTS if fixed else PIVOTS)[h][a]
        t = root(q, 16, 2 * slot + a)
        split = (1 - 2 * a) * u
        if slot & 2:
            split = pow(split, -1, q)
            value = [center(data[i + 32] + split * data[i], q) for i in range(32)]
        else:
            value = [center(data[i] + split * data[i + 32], q) for i in range(32)]
        leaves = []
        for s in (0, 1):
            y = (1 - 2 * s) * t
            v = [None] * 16
            for i in SLOTS:
                j = source(i, h, r)
                b = value[i] + y * value[i + 16]
                v[j] = center(b * pow(y, -1, q) if i < r else b, q)
            w = root(q, 17, 4 * slot + 2 * a + s)
            assert w * w % q == y % q
            weight = pow(w, -1, q) if h else w
            raw = leaf(v, weight, q)
            if fixed and h and fault != "row7":
                change_last_row(raw, v, weight, q)
            output = fixed_row if fixed else destination
            leaves.append([raw[output(i, h and fault != "order", r)] for i in SLOTS])
        joined = [None] * 32
        for i, (x, y) in enumerate(zip(*leaves, strict=True)):
            swapped = a if fixed or fault == "orientation" else int(i < 2 * r - 8 - h)
            plain = x + y - q
            assert max(abs(plain), abs(x - y)) < LIMIT
            joined[i + 16 * swapped] = plain - q * (plain // K)
            joined[i + 16 * (1 - swapped)] = multiply(q, t if swapped else pow(t, -1, q), x - y)
        sides.append(joined)
    out = [None] * 64
    for i, (x, y) in enumerate(zip(*sides, strict=True)):
        assert max(abs(x + y - q), abs(x - y)) < LIMIT
        out[i + 32 * h] = (x + y - q) % q
        out[i + 32 * (1 - h)] = multiply(q, u if h else pow(u, -1, q), x - y, rounded=True) % q
    return out


def validate(fixed):
    rng = Random(202612232326)
    cases = 0
    faults = Counter()
    for q in PRIMES:
        for slot in [0, 1, 2, 3, rng.randrange(1 << 15), (1 << 15) - 1]:
            t = root(q, 15, slot)
            c = t * t % q
            for edge in (False, True):
                values = [-LIMIT, -q, -1, 0, 1, q, LIMIT - 1]
                data = [rng.choice(values) if edge else rng.randrange(-q, q + 1) for _ in range(64)]
                poly = nmod_poly(data, q) ** 2
                gain = 8 * pow(R, -1, q) * (pow(c, -1, q) if slot & 2 else 1) % q
                expected = [int((poly[i] + c * poly[i + 64]) * gain) for i in range(64)]
                assert local_square(q, slot, data, fixed, None) == expected
                cases += 1
                if slot & 1:
                    for fault in ("order", "row7" if fixed else "orientation"):
                        assert local_square(q, slot, data, fixed, fault) != expected
                        faults[fault] += 1
    print("Squares, coefficients, reflected faults", cases, cases * 64, faults)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification assertions")
    enumerate_orders()
    verify_banks(PIVOTS, destination)
    validate(False)
    ranges(False)
    common()
    verify_fixed_terms()
    copy_counts()
    verify_banks(FIXED_PIVOTS, fixed_row)
    validate(True)
    ranges(True)
