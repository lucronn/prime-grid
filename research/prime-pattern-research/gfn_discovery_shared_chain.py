"""A free shifted-power table followed by arbitrary signed binary circuits."""

from ast import Assign, literal_eval, parse
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import ceil
from pathlib import Path

from gfn_discovery_batch_paircheck import (
    BLOCKS, BUDGET, GOOD, PRICE, ROWS, YEAR, probability_upper,
)


WIDTH = 131_072
TAG = 25
REPEATS = (WIDTH-7-90_000)//8-398
MARKS = WIDTH-REPEATS-2
MAXIMUM = MARKS*BLOCKS
TRIALS = ((Q(1), 1_562_424, 1_450_424), (Q(".99"), 1_578_221, 1_465_113))


def receipts():
    """Read the original literal receipts without evaluating the physical powers."""
    path = Path(__file__).with_name("gfn_discovery_batch_blocks.py")
    source = parse(path.read_text())
    rows, = [literal_eval(node.value) for node in source.body
             if isinstance(node, Assign) and getattr(node.targets[0], "id", None) == "RECEIPTS"]
    assert len(rows) == 14
    for row in rows:
        original, duplicates = row[4:6]
        assert original <= WIDTH-7 and original-8*(duplicates+398) >= 90_000
        assert duplicates <= REPEATS
    assert 20*(GOOD-1)**14 < (ROWS*BLOCKS)**14 <= 20*GOOD**14
    print("Draws, excess-repeat cap, mixed words per block", len(rows), REPEATS, MARKS)


def marked(integer, width):
    """Count nonconstant blocks of width including zero extension at the top."""
    x = abs(integer)
    mask = (1 << width)-1
    return sum(((x >> i) & mask) not in (0, mask) for i in range(x.bit_length()))


def tiny_circuits():
    # An undirected multigraph counts a repeated operand as two edges.
    seeds = (3 << 5, -7 << 17, 5 << 22)
    modulus = 16**4+1
    tested = wrong = shared = cancelled = 0
    for n in (2, 3):
        choices = []
        for i in range(n, 6):
            pairs = tuple(combinations_with_replacement(range(i), 2))
            choices.append(tuple((a, b, sign) for (a, b), sign in product(pairs, (1, -1))))
        for gates in product(*choices):
            numbers = list(seeds[:n])
            residues = [pow(3, e, modulus) for e in numbers]
            heads = []
            for j, (a, b, sign) in enumerate(gates):
                head = (2*j-3) << (3*j+1)
                heads.append(head)
                numbers.append(numbers[a]+sign*numbers[b]+head)
                residues.append(residues[a]*pow(residues[b], sign, modulus)*pow(3, head, modulus)
                                % modulus)
            paths = [0]*len(numbers)
            paths[-1] = 1
            coefficients = paths.copy()
            for i in range(len(numbers)-1, n-1, -1):
                a, b, sign = gates[i-n]
                paths[a] += paths[i]
                paths[b] += paths[i]
                coefficients[a] += coefficients[i]
                coefficients[b] += sign*coefficients[i]
            s = sum(v > 0 for v in paths[:n])
            t = sum(v > 0 for v in paths[n:])
            rank = t-s+1
            assert max(paths) <= 1 << rank
            assert all(abs(x) <= p for x, p in zip(coefficients, paths, strict=True))
            assert numbers[-1] == sum(x*y for x, y in zip(
                coefficients, [*seeds[:n], *heads], strict=True))
            assert pow(3, numbers[-1], modulus) == residues[-1]
            assert marked(numbers[-1], 5) <= (s+t)*(rank+3+6)
            wrong += max(map(abs, coefficients)) > 1
            cancelled += any(p and c == 0 for p, c in zip(paths, coefficients, strict=True))
            shared += max(paths[n:]) > 1
            tested += 1
    assert min(wrong, cancelled, shared) > 0
    print("Circuits, false unit caps, shared gates, cancellations", tested, wrong, shared, cancelled)


def cover_controls():
    """Enumerate overlapping signed words and check the fractional cover directly."""
    k = 4
    mask = (1 << k)-1
    checks = failed = 0
    for shifts in combinations_with_replacement(range(9), 3):
        for heads in product(range(-3, 4), repeat=3):
            terms = [a << j for a, j in zip(heads, shifts, strict=True)]
            x = abs(sum(terms))
            for i in range(x.bit_length()):
                if (x >> i) & mask in (0, mask):
                    continue
                relevant = [abs(v) for j, v in zip(shifts, terms, strict=True) if j < i+k]
                assert sum(min(1 << i, v) for v in relevant) >= 1 << i
                # Many small terms can carry into an otherwise empty position.
                failed += max(relevant) < 1 << i
                checks += 1
    assert failed
    print("Mixed positions, failures using one term only", checks, failed)


def capacity(g, b):
    """Maximize h(g-h+b) for integer 1 <= h <= g."""
    return g*b if g <= b else (g+b)**2//4


def slope(w, extra, marks=MARKS):
    """Upper affine bound for the clipped row capacity, anchored at zero gates."""
    assert 1 <= w <= 65536 and extra in (0, 1)
    b = w+TAG+1
    maximum = BLOCKS*marks

    def total(t):
        return capacity((1+extra)*t+1, b)

    lo, hi = 0, 65536
    assert total(lo) < maximum <= total(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if total(mid) < maximum:
            lo = mid
        else:
            hi = mid
    rate = max(Q(total(lo)-b, lo), Q(maximum-b, hi))
    assert total(lo) <= b+lo*rate and maximum <= b+hi*rate
    return b, rate


def minimum(n, w, extra, marks=MARKS):
    base, rate = slope(w, extra, marks)
    load = marks*(GOOD-(ROWS-n)*BLOCKS)
    return max(0, ceil((load-n*base)/rate))


def one_year(w, extra, marks=MARKS):
    base, rate = slope(w, extra, marks)
    jobs = (BUDGET*rate+marks*(ROWS*BLOCKS-GOOD))//(BLOCKS*marks-base)
    assert minimum(jobs, w, extra, marks) <= BUDGET < minimum(jobs+1, w, extra, marks)
    return jobs


def witness_changes():
    checked = missing = 0
    for bits in range(2, 9):
        modulus = 1 << bits
        for c in range(1, 32, 2):
            lost = set()
            for position in range(7):
                for e in range(modulus << position):
                    tag = e >> position
                    result = (c*e >> position) % modulus
                    if result in (0, modulus-1):
                        lost.add(tag)
                        assert (-c*tag) % modulus <= c
                        missing += c*tag % modulus not in (0, modulus-1)
                    checked += 1
            assert len(lost) <= c+1
    assert missing
    print("Multiplier checks and failures ignoring carries", checked, missing)
    marks = WIDTH-REPEATS-(8191+1)
    w = 16384+369
    jobs = one_year(w, 1, marks)
    print("Flexible witness, marks, path ceiling", marks, jobs)
    for density, quota, half in TRIALS:
        gates = minimum(quota, w, 1, marks)
        need = minimum(half, w, 1, marks)
        upper = probability_upper(jobs, density)
        print("Density, gates and years at quota and half, ms at half, upper %",
              str(density), gates, need, round(float(gates*PRICE/YEAR), 6),
              round(float(need*PRICE/YEAR), 6), round(1000*YEAR/need, 6),
              ceil(10**6*upper)/10**4)
        assert upper < Q(1, 2) and need > BUDGET


def campaign():
    for g, b in product(range(1, 90), range(1, 75)):
        assert capacity(g, b) == max(h*(g-h+b) for h in range(1, g+1))
    for density, _, half in TRIALS:
        assert probability_upper(half-1, density) < Q(1, 2) <= probability_upper(half, density)
    for extra in (0, 1):
        for w in (1, 4096, 16384):
            jobs = one_year(w, extra)
            base, rate = slope(w, extra)
            for t in range(65537):
                load = min(MAXIMUM, capacity((1+extra)*t+1, base))
                assert (load-base)*rate.denominator <= rate.numerator*t
            print("Extra shifted head, width, slope, one-year path ceiling", extra, w, rate, jobs)
            for density, quota, half in TRIALS:
                gates = minimum(quota, w, extra)
                need = minimum(half, w, extra)
                upper = probability_upper(jobs, density)
                assert need > BUDGET and upper < Q(1, 2)
                print("Density, gates and years at quota and half, ms at half, upper %",
                      str(density), gates, need, round(float(gates*PRICE/YEAR), 6),
                      round(float(need*PRICE/YEAR), 6), round(1000*YEAR/need, 6),
                      ceil(10**6*upper)/10**4)
        for density, _, half in TRIALS:
            lo, hi = 1, 65536
            while hi-lo > 1:
                mid = (lo+hi)//2
                if one_year(mid, extra) < half:
                    lo = mid
                else:
                    hi = mid
            assert one_year(lo, extra) < half <= one_year(hi, extra)
            print("First width left open", extra, str(density), hi,
                  one_year(lo, extra), one_year(hi, extra))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic and counting checks")
    receipts()
    tiny_circuits()
    cover_controls()
    campaign()
    witness_changes()
