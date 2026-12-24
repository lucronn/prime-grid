"""Finite occupancy calculations for one-word screens of fourth-power keys."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb


KEYS = 2675
BUCKETS = 1024
SPAN = 1 << 22
MASK = (1 << 32) - 1
LIMIT = 40
EDGE = Fraction(12, SPAN)


def rotate(value, shift):
    return ((value << shift) | (value >> (32-shift))) & MASK


def representative(positions):
    """Return the smallest equivalent mask and the number of distinct starts."""
    value = sum(1 << j for j in positions)
    forms = {rotate(value, (-j) % 32) for j in positions}
    return min(forms), len(forms)


def choose_bank():
    """Greedily equalize pair and triple counts under cyclic shifts."""
    pool = {}
    for triple in combinations(range(1, 32), 3):
        bits = (0, *triple)
        value, size = representative(bits)
        if size < 4 or value in pool:
            continue
        pairs = Counter(min(b-a, 32-b+a) for a, b in combinations(bits, 2))
        triples = Counter(representative(x)[0] for x in combinations(bits, 3))
        pool[value] = pairs, triples

    pair_counts, triple_counts = Counter(), Counter()

    def penalty(value):
        pairs, triples = pool[value]
        first = sum((2 if d == 16 else 1)*n*(2*pair_counts[d]+n) for d, n in pairs.items())
        second = sum(n*(2*triple_counts[t]+n) for t, n in triples.items())
        return first, second, value

    bank = []
    for _ in range(64):
        chosen = min(pool, key=penalty)
        pairs, triples = pool.pop(chosen)
        pair_counts.update(pairs)
        triple_counts.update(triples)
        bank.append(chosen)
    print("Pair counts by distance, triple maximum",
          [pair_counts[d] for d in range(1, 17)], max(triple_counts.values()))
    return bank


def split_rules(d):
    # Conditional on d independent stored tags in one bucket.
    p = 1-Fraction(7, 8)**d
    both = 1-2*Fraction(7, 8)**d+Fraction(6, 8)**d
    three = p*p*(1-Fraction(15, 16)**d)
    base = p**4
    common = full = (1-4095*EDGE)*base
    for changed in range(1, 5):
        weight = 7*8**(4-changed)*EDGE
        retained = p**(4-changed)
        common += weight*retained
        full += weight*(2*base-retained*both**changed)
    return {
        "three": (three+(1-three)*1024*EDGE, EDGE),
        "four": (base+(1-base)*4096*EDGE, EDGE),
        "one carry": ((1-4096*EDGE)*base+3584*EDGE*p**3+512*EDGE, EDGE),
        "common": (common, EDGE*base),
        "either": (full, EDGE*base),
    }


def subset_counts(target, incidence, total, width=1, edge=0):
    """Inclusion-exclusion coefficients grouped by masks avoiding a subset."""
    terms = [(0, 1)]
    while target:
        bit = target & -target
        target ^= bit
        entrants = incidence[bit.bit_length()-1]
        terms.extend([(used | entrants, -sign) for used, sign in terms])
    count = Counter()
    for used, sign in terms:
        extra = (used >> total).bit_count()
        first = used.bit_count()-extra
        count[first*(width-edge)+extra*edge] += sign
    return count


def coverage(terms, total, draws):
    return sum(n*(total-bits)**draws for bits, n in terms.items())


def direct_pairs(target, all_masks, width=1, edge=0):
    """Compare d=2 by counting ordered intersections with the target."""
    counts = Counter()
    for mask in all_masks:
        counts[mask & target] += width-edge
        if edge:
            counts[(mask | rotate(mask, 1)) & target] += edge
    return sum(i*j for a, i in counts.items() for b, j in counts.items() if a | b == target)


def orbit_models(bank):
    all_masks = [rotate(v, j) for v in bank for j in range(32)]
    total = len(all_masks)
    assert len(set(all_masks)) == total
    width = SPAN//total
    incidence = [0]*32
    extended = [v | rotate(v, 1) for v in all_masks]
    for i, value in enumerate(all_masks+extended):
        while value:
            bit = value & -value
            incidence[bit.bit_length()-1] |= 1 << i
            value ^= bit
    regular = [row % (1 << total) for row in incidence]
    assert all(row.bit_count() == total//8 for row in regular)
    single, double = Counter(), Counter()
    enriched = Counter()
    for mask in bank:
        for count, target in ((single, mask), (double, mask | rotate(mask, 31))):
            terms = subset_counts(target, regular, total)
            assert coverage(terms, total, 2) == direct_pairs(target, all_masks)
            count.update(terms)
        terms = subset_counts(mask, incidence, total, width, 12)
        assert coverage(terms, SPAN, 2) == direct_pairs(mask, all_masks, width, 12)
        enriched.update(terms)
    assert coverage(single, total, 1) == len(bank) and coverage(double, total, 1) == 0

    def rates(d):
        normal = Fraction(coverage(single, total, d), len(bank)*total**d)
        paired = 2*normal-Fraction(coverage(double, total, d), len(bank)*total**d)
        bypass = normal+(1-normal)*total*EDGE
        neighbor = (1-total*EDGE)*normal+(total-len(bank))*EDGE*paired+len(bank)*EDGE
        extra = Fraction(coverage(enriched, SPAN, d), len(bank)*SPAN**d)
        insertion = (1-len(bank)*EDGE)*extra+len(bank)*EDGE
        assert 0 <= normal <= neighbor <= bypass
        return {f"rotate{len(bank)}": (bypass, EDGE),
                f"neighbor{len(bank)}": (neighbor, EDGE),
                f"insert{len(bank)}": (insertion, EDGE)}
    return rates


def summarize(model):
    unit = 1 << 80
    masses = [comb(KEYS, d)*(BUCKETS-1)**(KEYS-d) for d in range(LIMIT+1)]
    denominator = BUCKETS**KEYS
    # First omitted binomial tail is bounded by the corresponding factorial moment.
    assert comb(KEYS, LIMIT+1)*64*KEYS*10**21 < BUCKETS**(LIMIT+1)
    assert 32*LIMIT*(LIMIT+1)*10**19 < unit
    table = [model(d) for d in range(LIMIT+1)]
    results = {}
    for name in table[0]:
        links = maxima = 0
        for which in (0, 1):
            tail = 0
            for d in range(LIMIT, 0, -1):
                rate = table[d][name][which]
                tail += (masses[d]*unit*rate.numerator)//(denominator*rate.denominator)
                links += tail
                maxima += unit**32-(unit-tail)**32
        reads, peak = Fraction(links, unit), Fraction(maxima, unit**32)
        results[name] = reads, peak
        lower = peak - Fraction(496, BUCKETS)*reads
        print(name, f"{float(reads):.10f}", f"{float(peak):.10f}", f"{float(lower):.10f}")
    return results


def boundary_checks(bank):
    # The next cell intersects the query exactly on offsets 0 through 11.
    size = SPAN//(32*len(bank))
    width = 32*size

    def code(v):
        return rotate(bank[(v % SPAN)//width], v//size % 32)

    checked = broken = 0
    for cell in range(32*len(bank)):
        edge = (1 << 32)-SPAN+cell*size+size
        for offset in range(13):
            query = (edge+offset) & MASK
            last = code(query)
            for saved in range(edge-12, edge+13, 4):
                if (query-saved) & MASK > 12:
                    continue
                stored = code((saved+3) & MASK)
                assert stored == code(saved & MASK)
                adjacent = query % size < 12 and stored == rotate(last, 31)
                assert query % width < 12 or stored == last or adjacent
                inserted = stored
                if saved % size >= size-12:
                    inserted |= rotate(stored, 1)
                assert query % width < 12 or inserted & last == last
                broken += stored != last
                checked += 1
    assert broken > 0
    print("Boundary checks and lost checks without edge handling", checked, broken)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for coverage checks")
    bank = choose_bank()
    print("Seeds", *(f"{m:08x}" for m in bank))
    for group in (bank[:32], bank):
        boundary_checks(group)
    small, large = orbit_models(bank[:32]), orbit_models(bank)
    result = summarize(lambda d: split_rules(d) | small(d) | large(d))
    print("Ratios common / three, neighbor64 / either, rotate64 / either",
          float(result["common"][1]/result["three"][1]),
          float(result["neighbor64"][1]/result["either"][1]),
          float(result["rotate64"][1]/result["either"][1]))
    margin = Fraction(1, 10**17)
    for trial, control, threshold in (("common", "three", 900), ("neighbor64", "either", 950),
                                      ("insert64", "either", 1000), ("insert64", "neighbor64", 1030)):
        assert 1000*(result[trial][1]+margin) < threshold*result[control][1]
    for trial, control, threshold in (("common", "three", 877), ("neighbor64", "three", 776),
                                      ("neighbor64", "either", 910), ("insert64", "three", 786)):
        reads, peak = result[control]
        lower = peak - Fraction(496, BUCKETS)*(reads+margin)
        assert 1000*(result[trial][1]+margin) < threshold*lower
