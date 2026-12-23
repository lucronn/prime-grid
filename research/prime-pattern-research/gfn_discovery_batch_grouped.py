"""Test lower charges for two-bit GFN updates without an intermediate state."""

from fractions import Fraction as Q
from itertools import product

from gfn_discovery_batch_paircheck import (
    BLOCKS, GOOD, PRICE, ROWS, SLOTS, YEAR, probability_upper,
)

CLASSES = range(5)
DIGITS = range(4)
WIDTH = 131_072
TARGET = 90_000
HEIGHT_LOSS = Q(2085, 1000)
HEIGHT = [HEIGHT_LOSS + (52 - HEIGHT_LOSS) / 4**s for s in CLASSES]
LOG3 = Q(1585, 1000)
LOG_BASE = Q(3959, 100)


def mark_controls():
    """Run the enclosing-word test in both possible phases."""
    cases = 0
    for width in (8, 10):
        for word in range(1 << width):
            bits = f"{word:0{width}b}"
            offset = (width - 8) // 2
            if len(set(bits[offset:offset+3])) > 1:
                assert min(word, 2**width - word) > 25
                cases += 1
    assert cases == 960
    # A marked word can lose its contradiction by dropping the outside groups.
    marked = "10000000"
    enclosing = "0" + marked + "0"
    assert int(enclosing[2:-2], 2) == 0

    # Positions 0..6 precede the defective group, which occupies 7..8.
    # The limits below require only the archimedean box at the two places.
    attainable = {}
    for valuation in (0, -1):
        for digit in DIGITS:
            peak = 0
            for previous in range(128):
                stem = f"{previous:07b}{digit:02b}"
                for steps in (3, 4):
                    size = 4**steps
                    for tail in range(max(0, -size * valuation - 25),
                                      min(size, 26 - size * valuation)):
                        bits = stem + format(tail, f"0{2 * steps}b")
                        marks = sum(len(set(bits[i:i+3])) > 1
                                    for i in range(min(9, len(bits)-7)))
                        peak = max(peak, marks)
            attainable[valuation, digit] = peak
    peaks = tuple(tuple(attainable[v, d] for d in DIGITS) for v in (0, -1))
    assert peaks == ((7, 9, 8, 9), (9, 8, 9, 7))
    print("Enclosed marked cases, maximum charges by digit", cases, peaks)
    return peaks


def tag_controls():
    """A reduced composite with 1548 an exponent of its unit group."""
    modulus = 80**2 + 1
    edges = {}
    targets = {}
    for exponent in range(2 * 1548):
        source = pow(3, exponent, modulus)
        for digit in DIGITS:
            end = 4*exponent + digit
            target = pow(3, end, modulus)
            assert target == pow(source, 4, modulus) * 3**digit % modulus
            label = (digit, end % 8)
            assert edges.setdefault((source, target), label) == label
            targets.setdefault(target, set()).add(end % 8)
    assert len(edges) < 2 * 1548 * len(DIGITS)
    assert max(map(len, targets.values())) == 2
    print("Small edges, targets, maximum tags", len(edges), len(targets), 2)


def directed(peaks):
    powers = {}
    self_cap = []
    for r in CLASSES:
        fixed = sum((3 * HEIGHT[r] + Q(1, 2) + d * LOG3) // LOG_BASE
                    for d in DIGITS)
        self_cap.append(fixed * min(2*r + 2, 9))
        for s in CLASSES:
            lanes = [(4 * HEIGHT[r] + d * LOG3 + HEIGHT[s]) // LOG_BASE
                     for d in DIGITS]
            weight = sum(lanes) * min(2*s + 2, 8)
            if s == 4:
                for limits in peaks:
                    weight = max(weight, sum(x*y for x, y in zip(lanes, limits)))
            powers[r, s] = weight
    print("Directed weights", [[powers[r, s] for s in CLASSES] for r in CLASSES])
    print("Self charges", self_cap)
    assert self_cap == [28, 16, 0, 0, 0]
    return powers, self_cap


def certify(powers, self_cap):
    """Verify all possible individual and paired physical slot changes."""
    pair = dict.fromkeys(powers, 0)
    pair[0, 0] = 40
    pair[1, 0] = pair[0, 1] = 8
    single = (129, 16, 0, 0, 0)  # Half-mark units.
    joint = 173
    diagonal = Q(201, 2)
    for r, x in product(CLASSES, repeat=2):
        assert 2*(powers[r, x] + self_cap[x]) <= 2*diagonal + single[r] - single[x]
    for r, s, x in product(CLASSES, repeat=3):
        assert powers[x, s] + powers[s, x] <= joint + pair[r, s] - pair[x, s]
    failures = 0
    for r, s, x, y in product(CLASSES, repeat=4):
        total = powers[x, y] + powers[y, x] + powers[r, y] + powers[s, x]
        failures += total > 2 * joint
        assert total <= 2 * joint + pair[r, s] - pair[x, y]
    assert failures == 6
    cap = (SLOTS - 1) * joint + diagonal
    print("Failures dropping pair potential, cap", failures, cap)
    return cap


def marks_per_pass():
    """Minimize the remaining charge over all integer gate-compatible receipts."""
    available = WIDTH - 7
    removed = (available - TARGET) // 8
    marks = TARGET - removed - 2
    assert marks == 84_865
    assert marks == min(TARGET + 8*d - 9*d - 2 for d in range(2*SLOTS, removed+1))
    assert 20*(GOOD-1)**14 < (ROWS*BLOCKS)**14 <= 20*GOOD**14
    return marks


def price(cap, marks):
    def required(count):
        live = max(0, GOOD - (ROWS - count)*BLOCKS)
        return -(-live*marks // cap)

    for multiplier in (1, Q(3, 2), 2):
        price_each = PRICE * multiplier
        budget = YEAR // price_each
        paths = (ROWS * BLOCKS - GOOD + budget * cap // marks) // BLOCKS
        assert required(paths) <= budget < required(paths+1)
        print("Price multiplier, admissions, path cap", multiplier, budget, paths)
        for density, jobs, half in ((1, 1_562_424, 1_450_424),
                                    (Q(".99"), 1_578_221, 1_465_113)):
            gross = probability_upper(paths, density)
            assert (gross < Q(1, 2)) == (multiplier > 1)
            assert probability_upper(half-1, density) < Q(1, 2)
            assert (paths < half) == (multiplier > 1)
            runs = required(jobs)
            minimum = required(half)
            print("Density, upper %, quota admissions, years, half admissions, years, ms",
                  density, -(-gross * 10**6 // 1) / 10_000, runs,
                  round(float(runs * price_each / YEAR), 9), minimum,
                  round(float(minimum * price_each / YEAR), 9),
                  round(1000 * YEAR / minimum, 9))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable certificate checks")
    tag_controls()
    weights, self_weights = directed(mark_controls())
    price(certify(weights, self_weights), marks_per_pass())
