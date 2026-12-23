"""One shared-stride parity series, direct blinded one-row replay, 2026-12-19.

Protocol before execution. Take R=4,8, M=2R, widths 8,4,2 and optionally 1.
For N_i=127+480(a+iΔ) use Δ=1,3,5 and starts 0, Δ, RΔ−1. For each fixed
stride build one series E(q)^7/(1+q^(Ms/24)) directly from binary products.
Compare every permitted ordinary prefix with a masked positive-norm count
and all individual marks with the signed box. Include A>s, the safe extra
start a=RΔ and invalid larger starts where an omitted predecessor is 127.
Check the exact lower clipping correction even when more than one earlier
level can enter.

Exhaust all joint independent residue choices on each valid progression,
including repeated residues, first odd at each stage and all-even paths.
Use one series coefficient per logical query. Compare call addresses and
the proposed slot with an independent descent on physical support masks.
Check product-of-misses on each fixed row, plus the control using one
shared residue throughout. Verify each proposed integer with FLINT, count
composite marks and changed proposals separately from prime-only masks.
Exhaust a smaller arbitrary-mask panel, then force all 23 successful depths
on sparse physical rows and check each endpoint fits the declared capacity.
Reject a claimed identity on any mismatch. No fitted prime probabilities.

Disjoint follow-up: retain all earlier panels. At R=2,4 and M=8R use four
separate pools [(j-1)R,jR) with widths 8,4,2,1. Exhaust each joint choice
at the three slopes and three valid origins, including the prefix product
test. Exercise both endpoint hits on each disjoint physical arm at h=10,
R=2^17, M=16R and a full all-even path. Use separate counters.
"""

from collections import Counter
from functools import cache
from itertools import product
from math import prod

from flint import fmpz

from prime_norm_half_jump import first, positive, second


def series(limit, gap):
    """Independent product for E^7 followed by geometric precision doubling."""
    mask = (1 << (limit+1))-1
    coefficients = 1
    for step in (1, 2, 4):
        for shift in range(step, limit+1, step):
            coefficients ^= (coefficients << shift) & mask
    numerator = coefficients
    while gap <= limit:
        coefficients ^= (coefficients << gap) & mask
        gap *= 2
    return numerator, coefficients


def choose(residues, depth, modulus, read):
    """The selector consumes only one prefix parity at each branch."""
    for j, residue in enumerate(residues, 1):
        end = 1 << (depth-j)
        if not read(residue, end):
            continue
        start = 0
        while end-start > 1:
            middle = (start+end)//2
            if read(residue, middle):
                end = middle
            else:
                start = middle
        return residue+modulus*start, j
    return None, 0


def masks(r, depth):
    return [[sum(1 << (residue+2*r*i) for i in range(length))
             for length in range(2**(depth-1)+1)] for residue in range(r)]


def reference(word, rows, depth, residues):
    """Independent local intervals in the physical row, recording the implied prefixes."""
    trace = []
    for j, residue in enumerate(residues, 1):
        prefixes = rows[residue]
        hi = 1 << (depth-j)
        trace.append((residue, hi))
        if (word & prefixes[hi]).bit_count() % 2 == 0:
            continue
        lo = 0
        while hi-lo > 1:
            mid = (lo+hi)//2
            trace.append((residue, mid))
            left = prefixes[mid] ^ prefixes[lo]
            if (word & left).bit_count() % 2:
                hi = mid
            else:
                lo = mid
        winner = prefixes[hi] ^ prefixes[lo]
        assert winner & word and winner.bit_count() == 1
        return (winner.bit_length()-1, j), trace
    return (None, 0), trace


def arbitrary():
    rows = masks(2, 2)
    stats = Counter()
    for word, residues in product(range(256), product(range(2), repeat=2)):
        def read(r, length):
            return (word & rows[r][length]).bit_count() % 2

        pick = choose(residues, 2, 4, read)
        assert pick == reference(word, rows, 2, residues)[0]
        stats["paths"] += 1
        stats["all even"] += not pick[1]
        stats["overlap then hit"] += residues[0] == residues[1] and pick[1] == 2
    assert stats["overlap then hit"] and stats["all even"]
    print("arbitrary", dict(stats))


def label(anchor, slope, i):
    return 127+480*(anchor+i*slope)


@cache
def is_prime(value):
    return bool(fmpz(value).is_prime())


def coefficients(r, slope, rows, numerator, denominator, signed, counts, stats):
    """All four prefixes are evaluated at a common geometric step for this panel."""
    gap = 20*slope*2*r
    for anchor in (0, slope, r*slope-1, r*slope, (r+1)*slope, 2*r*slope, 4*r*slope):
        base = label(anchor, slope, 0)
        marks = primes = 0
        for i in range(16*r):
            value = label(anchor, slope, i)
            count = counts[value]
            assert signed[(value-31)//32] == count
            assert (numerator >> ((value-7)//24)) & 1 == count % 2
            prime = is_prime(value)
            assert not prime or count % 2
            marks |= (count % 2) << i
            primes |= prime << i
            stats["positive labels"] += 1
            stats["composite marks"] += (count % 2)-prime
            stats["multiple points"] += count > 1
        for residue, prefix in enumerate(rows):
            origin = (base-7)//24+20*slope*residue
            preceding = (denominator >> (origin-gap)) & 1 if origin >= gap else 0
            stats["several predecessors"] += origin >= 2*gap
            for length in range(1, 9):
                raw = (denominator >> (origin+(length-1)*gap)) & 1
                exact = (marks & prefix[length]).bit_count() % 2
                assert raw ^ preceding == exact
                if anchor <= r*slope:
                    assert raw == exact
                if anchor == (r+1)*slope and residue == r-1:
                    assert raw != exact
                    stats["forced 127"] += 1
                stats["prefix comparisons"] += 1
                stats["unclipped errors"] += raw != exact
        if anchor < r*slope:
            assert base < r*480*slope
            stats["above single step"] += base > 480*slope
            yield anchor, marks, primes


def run_panel(r, slope, rows, shared, anchor, marked, primes, arms, stats):
    start = (label(anchor, slope, 0)-7)//24
    step = 20*slope
    gap = step*2*r
    even_counts = []
    for j in range(1, arms+1):
        length = 1 << (4-j)
        even_counts.append(sum((marked & row[length]).bit_count() % 2 == 0 for row in rows))
    stopped = 0
    shared_stops = 0
    calls = []

    def read(residue, length):
        calls.append((residue, length))
        end = start+step*residue+(length-1)*gap
        return (shared >> end) & 1

    for residues in product(range(r), repeat=arms):
        calls.clear()
        pick, arm = choose(residues, 4, 2*r, read)
        expected, transcript = reference(marked, rows, 4, residues)
        assert (pick, arm) == expected and calls == transcript
        assert len(calls) == (4 if arm else arms)
        assert len(set(calls)) == len(calls)
        oracle = reference(primes, rows, 4, residues)[0]
        stats["changed proposals"] += pick != oracle[0]
        stats["paths"] += 1
        stats["reads"] += len(calls)
        stats["overlapping plans"] += len(set(residues)) < arms
        stats["arm "+str(arm)] += 1
        if pick is None:
            stopped += 1
            shared_stops += len(set(residues)) == 1
            continue
        assert marked >> pick & 1
        value = label(anchor, slope, pick)
        verified = bool(fmpz(value).is_prime())
        assert verified == bool(primes >> pick & 1)
        stats["verified"] += verified
        stats["false proposals"] += not verified
        residue = residues[arm-1]
        stats["odd above one"] += (marked & rows[residue][1 << (4-arm)]).bit_count() > 1
    assert stopped == prod(even_counts)
    stats["conditioned products"] += 1
    stats["shared residue errors"] += stopped != shared_stops*r**(arms-1)


def labels():
    stats = Counter()
    for r, slope in product((4, 8), (1, 3, 5)):
        rows = masks(r, 4)
        maximum = label(4*r*slope, slope, 16*r-1)
        k = (maximum.bit_length()+1)//2
        signed = Counter(first(i)+second(j) for i in range(-2**(k-3), 2**(k-3))
                         for j in range(-2**(k-4), 2**(k-4)))
        counts = positive(maximum)
        numerator, shared = series((maximum-7)//24, 20*slope*2*r)
        for anchor, marked, primes in coefficients(r, slope, rows, numerator, shared,
                                                  signed, counts, stats):
            for arms in (3, 4):
                run_panel(r, slope, rows, shared, anchor, marked, primes, arms, stats)
    assert all(stats["arm "+str(j)] for j in range(5))
    assert stats["shared residue errors"] and stats["false proposals"] and stats["odd above one"]
    print("labels", dict(stats))


def physical():
    depth = 23
    r = 2**17
    modulus = 2*r
    capacity = modulus*2**22
    stats = Counter()
    for arms in (6, 16, 23):
        residues = tuple([r-1]+list(range(arms-1)))
        for target in range(arms+1):
            for edge in (False, True):
                hits = set()
                if target:
                    rank = (1 << (depth-target))-1 if edge else 0
                    hits.add(residues[target-1]+rank*modulus)
                calls = []

                def read(residue, length):
                    last = residue+(length-1)*modulus
                    assert last < capacity
                    calls.append(last)
                    return sum(i <= last and i % modulus == residue for i in hits) % 2

                pick, arm = choose(residues, depth, modulus, read)
                assert arm == target and (pick in hits if target else pick is None)
                assert len(set(calls)) == len(calls) == (depth if target else arms)
                stats["paths"] += 1
                stats["physical calls"] += len(calls)
                stats["all even"] += not target
    print("physical", dict(stats))


def disjoint():
    stats = Counter()
    for r, slope in product((2, 4), (1, 3, 5)):
        modulus = 8*r
        rows = masks(4*r, 4)
        pools = [range(j*r, (j+1)*r) for j in range(4)]
        maximum = label(r*slope-1, slope, 8*modulus-1)
        gap = 20*slope*modulus
        _, shared = series((maximum-7)//24, gap)
        counts = positive(maximum)
        for anchor in (0, slope, r*slope-1):
            start = (label(anchor, slope, 0)-7)//24
            marks = sum((counts[label(anchor, slope, i)] % 2) << i for i in range(8*modulus))
            misses = []
            for j, pool in enumerate(pools):
                length = 8 >> j
                misses.append(sum(not ((marks & rows[b][length]).bit_count() % 2) for b in pool))
            stopped = 0
            calls = []

            def read(residue, length):
                calls.append((residue, length))
                return (shared >> (start+20*slope*residue+(length-1)*gap)) & 1

            for residues in product(*pools):
                arms = [rows[b][8 >> j] for j, b in enumerate(residues)]
                assert sum(arms).bit_count() == 15
                calls.clear()
                answer = choose(residues, 4, modulus, read)
                expected, trace = reference(marks, rows, 4, residues)
                assert answer == expected and calls == trace and len(calls) == 4
                stats["toy paths"] += 1
                stats["toy calls"] += len(calls)
                pick, arm = answer
                if arm:
                    assert marks >> pick & 1
                    stats["verified"] += is_prime(label(anchor, slope, pick))
                else:
                    stopped += 1
            assert stopped == prod(misses)
            stats["all even"] += stopped
            stats["fixed-row products"] += 1
    r = 2**17
    modulus = 16*r
    capacity = modulus*2**22
    residues = tuple((j+1)*r-1 for j in range(10))
    for arm in range(11):
        for offset in ((0, 2**(23-arm)-1) if arm else (0,)):
            hit = residues[arm-1]+modulus*offset if arm else None
            endpoints = []

            def physical_read(residue, length):
                end = residue+(length-1)*modulus
                assert end < capacity
                endpoints.append(end)
                return hit is not None and hit % modulus == residue and hit <= end

            assert choose(residues, 23, modulus, physical_read) == (hit, arm)
            assert len(set(endpoints)) == len(endpoints) == (23 if arm else 10)
            stats["physical paths"] += 1
            stats["physical calls"] += len(endpoints)
    print("disjoint", dict(stats))


if __name__ == "__main__":
    arbitrary()
    labels()
    physical()
    disjoint()
