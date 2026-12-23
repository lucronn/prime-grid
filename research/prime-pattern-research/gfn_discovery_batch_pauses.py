"""Charge marked eight-step GFN windows without requiring contiguous execution."""

from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt

from gfn_discovery_batch_pairs import (
    JOBS, LOG_BASE, LOG_THREE, PACKED, PRICE, THRESHOLD, YEAR, suffix,
)


SHARES = tuple(Q(x, 500) for x in (457, 250, 100, 75, 43, 43, 43, 43))
POTENTIAL = (14, 2, 2, 0, 0, 0, 0, 0)
SLOTS = (16 << 30)//PACKED


def last_defects(marked, defects):
    """Charge each marked start to the last defect in its eight updates."""
    counts = Counter()
    for start in marked:
        end = start+7
        while end >= start and not defects[end]:
            end -= 1
        assert end >= start
        counts[end] += 1
    for at, count in counts.items():
        assert count <= 8 and not any(defects[at+1:at+count])
    return counts


def marker_checks():
    patterns = charges = 0
    for defects in product((False, True), repeat=11):
        possible = [i for i in range(4) if any(defects[i:i+8])]
        for flags in product((0, 1), repeat=len(possible)):
            marked = [i for i, flag in zip(possible, flags) if flag]
            counts = last_defects(marked, defects)
            assert sum(counts.values()) == len(marked)
            patterns += 1
            charges += len(marked)
    # Seven earlier alternating bits permit all eight starts to be marked.
    # Check the word seen by the last start for every permitted exact tail.
    targets = defaultdict(set)
    for v, bit, word in product((-1, 0), (0, 1), range(128)):
        if abs(128*v+word) > 25:
            continue
        suffix_bits = tuple(map(int, f"{word:07b}"))
        prefix = tuple(bit ^ (i % 2) for i in range(7, 0, -1))
        bits = prefix+(bit,)+suffix_bits
        marks = [j for j in range(8) if len(set(bits[j:j+3])) > 1]
        charged = last_defects(marks, [i == 7 for i in range(15)])
        if charged[7] == 8:
            targets[v].add(bit)
    assert targets == {0: {1}, -1: {0}}
    print("Abstract patterns, marks, possible eight-mark bits", patterns, charges, dict(targets))


def moments(r, s, power, *, refine):
    """Sum the maximum first or second powers of the marks over each bit."""
    cap = [(2*suffix(r)+b*LOG_THREE+suffix(s))//LOG_BASE for b in (0, 1)]
    if s == 7 and refine:
        return max(cap)*8**power + min(cap)*7**power
    return sum(cap)*(1+s)**power


def weights():
    first = {}
    original = tuple(Q(n, 160) for n in (147, 80, 32, 24, 13, 13, 13, 13))
    initial_potential = (15, 2, 2, 0, 0, 0, 0, 0)
    initial = revised = 0
    for r, s in product(range(8), repeat=2):
        old = moments(r, s, 2, refine=False)
        new = moments(r, s, 2, refine=True)
        initial = max(initial, old/(original[r]*(1-original[s])))
        revised = max(revised, new/(SHARES[r]*(1-SHARES[s])))
        first_bound = 17+initial_potential[r]-initial_potential[s]
        assert moments(r, s, 1, refine=False) <= first_bound
        first[r, s] = moments(r, s, 1, refine=True)
        assert first[r, s] <= 16+POTENTIAL[r]-POTENTIAL[s]
    assert initial < 304 and revised < 271
    assert first[0, 7]+first[7, 0] == 32
    assert all(first[i, j]+first[j, i] <= 32 for i, j in first)
    # On a self-edge the unit source must equal 1 or 1/3 at a lane.
    assert suffix(1)+2 < LOG_BASE and suffix(0)+2 < 2*LOG_BASE
    print("Unrefined and refined second moment ratios, first moment rows", initial, revised)
    for r in range(8):
        print(r, [first[r, s] for s in range(8)])
    return first


def small_trajectories():
    """Use exact small modular powers with changing rational representatives."""
    rows = []
    for lane, base in enumerate((4, 8, 10, 14)):
        modulus = base**4+1
        bits = f"{0x8D509B+lane*7919:024b}"[1:]
        exponent = 1
        values = [Q(3)]
        defects = []
        for j, bit in enumerate(map(int, bits)):
            exponent = 2*exponent+bit
            c = 1+(j+lane) % 7
            while gcd(c, modulus) > 1:
                c += 1
            a = (pow(3, exponent, modulus)*c) % modulus
            if a > modulus//2:
                a -= modulus
            value = Q(a, c)
            predicted = 3**bit*values[-1]**2
            diff = predicted-value
            assert diff.numerator % modulus == 0 and gcd(diff.denominator, modulus) == 1
            defects.append(bool(diff))
            values.append(value)
        marked = [j for j in range(len(bits)-7) if len(set(bits[j:j+3])) > 1]
        counts = last_defects(marked, defects)
        rows.append((values, counts))
    lengths = []
    for gap in (0, 1, 7, 127):
        layers = defaultdict(set)
        mass = Counter()
        for lane, (values, charges) in enumerate(rows):
            tick = gap*lane
            for j, (a, b) in enumerate(zip(values, values[1:])):
                tick += gap*((j+lane) % 3)
                layers[tick].add(a)
                layers[tick+1].add(b)
                mass[tick] += charges[j]
                tick += 1
        assert sum(mass.values()) == sum(sum(m.values()) for _, m in rows)
        lengths.append((gap, sum(map(len, layers.values())), sum(mass.values())))
    print("Pause parameter, active entries, marks", lengths)


def cache_checks(first):
    """Enumerate overlapping residence intervals, including evictions and ties."""
    patterns = pairs = self_pairs = repeated = 0
    for requests in product(range(3), repeat=6):
        # Two slots, FIFO. Each residency has its own index.
        live = []
        layers = []
        clocks = []
        loads = []
        for t, value in enumerate(requests):
            if value not in [loads[i] for i in live]:
                if len(live) == 2:
                    clocks[live.pop(0)][1] = t
                live.append(len(loads))
                loads.append(value)
                clocks.append([t, len(requests)])
            layers.append(tuple(live))
        direct = Counter((i, j) for group in layers for i in group for j in group)
        overlap = {(i, j) for i, (a, b) in enumerate(clocks)
                   for j, (c, d) in enumerate(clocks) if max(a, c) < min(b, d)}
        assert set(direct) == overlap
        assert sum(i < j for i, j in overlap) <= len(loads)-1
        for classes in ((0, 7, 1), (2, 1, 0)):
            charge = {}
            for i, j in overlap:
                if i == j:
                    charge[i, j] = 2
                else:
                    charge[i, j] = first[classes[loads[i]], classes[loads[j]]]
            expanded = sum(charge[edge]*n for edge, n in direct.items())
            extras = sum(charge[edge]*(n-1) for edge, n in direct.items())
            assert expanded-extras == sum(charge.values()) <= 34*len(loads)
            repeated += extras > 0
        patterns += 1
        pairs += sum(i < j for i, j in overlap)
        self_pairs += len(loads)
    print("Two-slot traces, co-resident pairs, self pairs, repeats", patterns, pairs, self_pairs, repeated)


def replacement_checks(first):
    """Count new overlaps and one-way replacements at a common boundary."""
    count = 0
    for size in (1, 2, 3):
        for batch in range(1, size+1):
            for classes in product(range(8), repeat=2*batch):
                old = classes[:batch]
                new = classes[batch:]
                # Grant the full two-way allowance against each persistent resident.
                used = 32*batch*(size-batch)+2*batch
                used += sum(first[r, s] for r in old for s in new)
                used += sum(first[r, s] for i, r in enumerate(new)
                            for j, s in enumerate(new) if i != j)
                delta = sum(POTENTIAL[r]-POTENTIAL[s] for r, s in zip(old, new))
                cap = (32*size-14)*batch+batch*delta
                assert used <= cap
                assert 2*cap <= 2*(39*size-21)*batch+(size+1)*delta
                count += 1
    print("Simultaneous old-new assignments checked", count)


def ceil_root(square):
    return 1+isqrt((square.numerator-1)//square.denominator)


def price():
    assert SLOTS == 199
    cap = 32*(SLOTS-1)+2
    budget = int(Decimal(YEAR)/PRICE)
    assert budget*PRICE <= YEAR < (budget+1)*PRICE
    for jobs in JOBS:
        core = jobs-1_124_438
        mass = THRESHOLD*core
        current = ceil_root(Q(4*THRESHOLD**2*core, 271))
        prior = ceil_root(Q(400*THRESHOLD**2*core, 173**2))
        assert current*100 >= 95*prior
        print("Ratio to the prior contiguous floor", round(current/prior, 9))
        print("Jobs, core, marks", jobs, core, mass)
        for label, bound in (
            ("ordinary", ceil_root(Q(THRESHOLD**2*core, 384))),
            ("shares", ceil_root(Q(4*THRESHOLD**2*core, 304))),
            ("bit", current),
            ("bounded", (mass+16*SLOTS-1)//(16*SLOTS)),
            ("admissions without repeats", (mass+cap-1)//cap),
        ):
            print(label, bound, round(bound*PRICE/YEAR, 9),
                  round(Decimal(1000*YEAR)/bound, 9),
                  round(Decimal(bound*PACKED)/320_000_000_000/YEAR, 9))
        for charge in (cap, 32*SLOTS-14, 39*SLOTS-21):
            repeat = mass-charge*budget
            minimum = (mass+charge-1)//charge
            print("Charge, admissions without repeats, years, repeat marks and fraction",
                  charge, minimum, round(minimum*PRICE/YEAR, 9), repeat, round(repeat/mass, 9))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    marker_checks()
    first_moments = weights()
    small_trajectories()
    cache_checks(first_moments)
    replacement_checks(first_moments)
    price()
