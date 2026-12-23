"""A fixed-precision fractional decision, checked on small integers and archived hits."""

from bisect import bisect_left
from hashlib import sha256
from itertools import accumulate
from math import comb, lcm

from flint import fmpz

from proth_eta import COUNT, EXPONENT
from proth_eta_band34 import LIVE, MASK_SHA, current_mask, records, selected
from proth_eta_harmonic import LAST
from proth_eta_wide import AVAILABLE


BITS = EXPONENT+28


def threshold(size, gap):
    """First admissible start depth for an entire group of this size."""
    budget = 4*BITS*size
    if gap == 1:
        shift = 0
    else:
        shift = 2*((1 << gap)-1)
        budget *= gap+1
    a = max(34, shift)
    while a*(1 << (a-shift)) < budget:
        a += 1
    return a


def schedule():
    depth = (LIVE-1).bit_length()
    assert depth == 23
    assert 53*8*BITS*LIVE*27 < 1 << 64
    assert EXPONENT+1-LAST > 31_537_160
    a = 34
    groups = stages = 0
    while a < threshold(LIVE, 1):
        size = (a << a)//(4*BITS)
        assert threshold(size, 1) <= a < threshold(size+1, 1)
        groups += (LIVE+size-1)//size
        stages += 1
        a += 1
    print("First full-batch depth and prior root queries at maximum population", a, groups)
    early = stages
    for gap in range(1, 27):
        assert threshold(LIVE, gap) <= a
        stop = min(LAST, threshold(LIVE, gap+1))
        count = (stop-a+gap-1)//gap
        stages += count
        a += count*gap
    assert LAST <= a < LAST+26 and threshold(LIVE, 27) > LAST
    print("Stage count, final depth before truncation", stages, a)
    total = stages-early+groups+depth*LIVE
    assert total == 117_232_174
    print("Worst-case requests, seconds per request", total, AVAILABLE/total)


def small():
    checked = positive = multiple = 0
    for a, gap in ((4, 1), (5, 1), (5, 2), (7, 2), (12, 3)):
        top = 1 << (a+gap)
        j = (1 << gap)-1
        scale = lcm(*range(1, j+1))
        # Plant known divisors, including repeated powers and factor-free intervals.
        primes = [p for p in range((1 << a)+1, top+50) if fmpz(p).is_prime()]
        for p in primes[:5]+primes[-3:]:
            for value in (p, p*p, p*primes[-1], p*primes[0]):
                square = value**2
                if square <= top:
                    continue
                coeff = comb(square-1, top)
                factors = [int(q) for q, _ in fmpz(value).factor() if q <= top]
                target = sum((square//q)*sum(scale//i for i in range(1, top//q+1))
                             for q in factors)
                assert -scale*(coeff-1) % square == target % square
                if target*4 <= square:
                    crossed = (2*scale*(coeff-1)//square) % 2
                    assert crossed == bool(factors)
                    assert ((2*scale*(coeff-1)) % square) % 2 == crossed
                    checked += 1
                    positive += crossed
                    multiple += len(factors) > 1
    assert positive and multiple
    print("Direct coefficient decisions, hits, multiple distinct factors", checked, positive, multiple)


def locate(offsets, phase, query):
    """Read the parent once. For an occupied node query just the left child."""
    if phase < 26:  # Includes the maximum error of 24 units after repeated subtractions.
        return 0, []
    if len(offsets) == 1:
        return 0, offsets
    mid = len(offsets)//2
    left = query(offsets[0], offsets[mid])
    lcount, low = locate(offsets[:mid], left, query)
    rcount, high = locate(offsets[mid:], phase-left, query)
    return 1+lcount+rcount, low+high


def archived():
    mask = current_mask()
    for a in (31, 32, 33):
        span = 1 << (a-23)
        length = span//8
        words = {}
        for t, p in records():
            if p.bit_length() == a+1 and selected(mask, t):
                words[t] = words.get(t, 0)+(1 << 96)//p
        assert len(words) < 1 << 19
        keys = sorted(words)
        prefix = list(accumulate((words[t] for t in keys), initial=0))

        def query(lo, hi):
            # Emulate a phase calculation with 32 guard bits from the recorded terms.
            return (prefix[bisect_left(keys, hi)]-prefix[bisect_left(keys, lo)]) >> 32

        roots = calls = 0
        recovered = set()
        largest = 0
        for start in range(0, COUNT, span):
            base = start//8
            raw = int.from_bytes(mask[base:base+length], "little")
            largest = max(largest, raw.bit_count())
            if raw == 0:
                continue
            roots += 1
            total = query(start, start+span)
            if total == 0:
                continue
            offsets = []
            while raw:
                bit = raw & -raw
                offsets.append(start+bit.bit_length()-1)
                raw -= bit
            count, hits = locate(offsets, total, query)
            recovered.update(hits)
            calls += count
        assert 4*BITS*largest <= a << a
        assert recovered == words.keys()
        print("Depth, max batch, roots, total phase requests, exclusions",
              a+1, largest, roots, roots+calls, len(recovered))
        for t in recovered:
            mask[t//8] &= ~(1 << (t % 8))
    assert sha256(mask).hexdigest() == MASK_SHA
    assert int.from_bytes(mask, "little").bit_count() == LIVE
    print("Verified mask", MASK_SHA)


if __name__ == "__main__":
    schedule()
    small()
    archived()
