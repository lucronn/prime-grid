"""Conditional cost of raw-parity filtering and adaptive interval decisions."""

from bisect import bisect_right
from math import comb, factorial, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz

from proth_diffusion_cm import HITS as CM_HITS, STOP, cm_mask
from proth_diffusion_walk import HITS as WALK_HITS
from proth_eta import COUNT, EXPONENT, LIMIT, LOSS, POSSIBLE, SURVIVORS
from proth_eta_artin import HITS as ARTIN_HITS
from proth_eta_band34 import LIVE as PRIOR
from proth_eta_inverse import WITNESSES
from proth_eta_products import even_parity
from proth_eta_shift_extract import HITS as SHIFT_HITS


ELIGIBLE = 4_798_585
SPECIAL = 440
OUTSIDE = POSSIBLE - SURVIVORS
QUESTIONS = 19
FINALISTS = 11
YEAR = 365 * 86_400
PROOF = 2_256_001
SETUP = 1_000


def schedule(size, questions, slots):
    """Keep enough capacity after each probe to bisect a positive block."""
    last = [slots << j for j in reversed(range(questions - 1))]
    first = size - sum(last)
    assert 0 < first <= slots << (questions - 1)
    # A balanced first pair reduces the chance of even cancellation.
    if last and first < last[0]:
        total = first + last[0]
        first = total//2
        last[0] = total - first
    return [first, *last]


def locate(query, select, reverse, size=ELIGIBLE, width=COUNT,
           questions=QUESTIONS, slots=FINALISTS):
    """query(lo,hi) gives raw XOR on [lo,hi). select(i) gives eligible label i."""
    def label(i):
        return select(size - 1 - i if reverse else i)

    def probe(count):
        edge = label(count - 1)
        return query(edge, width) if reverse else query(0, edge + 1)

    lo = 0
    for step in schedule(size, questions, slots):
        hi = lo + step
        if probe(hi):
            while hi - lo > slots:
                mid = (lo + hi) // 2
                if probe(mid):
                    hi = mid
                else:
                    lo = mid
            return tuple(label(i) for i in range(lo, hi))
        lo = hi
    return ()


def selector(mask):
    """Index the archived bitmap in 4,096-byte blocks for short rank lookups."""
    width = 4096
    counts = [0]
    for offset in range(0, len(mask), width):
        bits = int.from_bytes(mask[offset:offset + width], "little")
        counts.append(counts[-1] + bits.bit_count())
    assert counts[-1] == ELIGIBLE

    def select(rank):
        assert 0 <= rank < ELIGIBLE
        block = bisect_right(counts, rank) - 1
        rank -= counts[block]
        offset = block * width
        bits = int.from_bytes(mask[offset:offset + width], "little")
        index = 8 * offset
        span = 8 * width
        while span > 1:
            span //= 2
            lower = bits & ((1 << span) - 1)
            amount = lower.bit_count()
            if rank < amount:
                bits = lower
            else:
                rank -= amount
                index += span
                bits >>= span
        assert rank == 0 and bits == 1
        return index

    return select


def archive_controls():
    rows = [*WITNESSES.items(), *ARTIN_HITS, *SHIFT_HITS, *WALK_HITS, *CM_HITS]
    assert len(rows) == len({t for t, q in rows}) == PRIOR - ELIGIBLE == 93
    for t, q in rows:
        even_parity(t, q)
    assert OUTSIDE == 562_813
    mask = cm_mask()
    select = selector(mask)
    print("Verified additional zeros, eligible and outside", len(rows), ELIGIBLE, OUTSIDE)
    archive_probes(mask, select, QUESTIONS, FINALISTS)
    archive_probes(mask, select, 23, 1)


def archive_probes(mask, select, questions, slots):
    blocks = schedule(ELIGIBLE, questions, slots)
    assert sum(blocks) == ELIGIBLE and 2 * blocks[0] <= ELIGIBLE
    assert all(0 < n <= slots << (questions-i-1) for i, n in enumerate(blocks))
    probes = []
    boundaries = []
    for reverse in (False, True):
        def index(rank):
            return select(ELIGIBLE - 1 - rank if reverse else rank)

        boundaries.append(index(blocks[0] - 1))
        start = 0
        for block in blocks:
            for rank in (start, start + block // 2, start + block - 1):
                target = index(rank)
                calls = []

                def supplied(lo, hi):
                    calls.append((lo, hi))
                    return lo <= target < hi

                result = locate(supplied, select, reverse, questions=questions, slots=slots)
                assert target in result and len(result) <= slots
                assert len(calls) <= questions
                assert all(mask[t // 8] >> (t % 8) & 1 for t in result)
                probes.append(len(calls))
            start += block
    assert boundaries[0] < boundaries[1]
    print("First block endpoints, supplied singleton cases, maximum calls",
          boundaries, len(probes), max(probes))


def exhaustive():
    """Try every raw vector on a 12-label graph containing three contaminants."""
    labels = (0, 1, 3, 4, 6, 7, 8, 10, 11)
    clean = sum(1 << t for t in labels)
    total = safe = 0
    for raw in range(1 << 12):
        for reverse in (False, True):
            order = labels[::-1] if reverse else labels
            calls = []

            def query(lo, hi):
                calls.append((lo, hi))
                return ((raw >> lo) & ((1 << (hi - lo)) - 1)).bit_count() % 2

            result = locate(query, labels.__getitem__, reverse, len(labels), 12, 3, 2)
            assert len(calls) <= 3 and len(result) <= 2
            blocks = [order[:3], order[3:7], order[7:]]
            odd = [sum(raw >> t & 1 for t in block) % 2 for block in blocks]
            dirty = raw & ~clean
            lo, hi = calls[0]
            first_dirty = dirty >> lo & ((1 << (hi - lo)) - 1)
            if (not dirty and any(odd)) or (not first_dirty and odd[0]):
                assert any(raw >> t & 1 for t in result)
                safe += 1
            total += 1
    print("Exhaustive raw vectors with directions and guaranteed recoveries", total, safe)


def raw_controls():
    count = false = 0
    for m in (9, 11, 13, 15):
        for t in range(64):
            n = 1 + ((2 + 3 * t) << m)
            factors = fmpz(n).factor()
            bit = prod(e + 1 for p, e in factors) // 2 % 2
            raw = 0
            for x in range(1, isqrt(n) + 1, 2):
                y = isqrt(n - x * x)
                raw ^= int(y > 0 and x * x + y * y == n)
            odds = [(p, e) for p, e in factors if e % 2]
            assert raw == bit == (len(odds) == 1 and odds[0][1] % 4 == 1)
            prime = bool(fmpz(n).is_prime())
            assert not prime or raw
            false += raw and not prime
            count += 1
    # A Proth composite with every factor beyond the sparse 40-bit trial searches.
    q = (1 << 61) - 1
    h = -pow(2, -149, q * q) % (q * q) + 108 * q * q
    n = 1 + (h << 149)
    p, remainder = divmod(n, q * q)
    assert remainder == 0 and h < 1 << 149 and n % 24 == 17
    assert fmpz(p).is_prime() and fmpz(q).is_prime() and p > q > 1 << 40
    assert pow(3, (n - 1) // 2, n) != n - 1
    print("Direct two-square checks and composite hits", count, false)
    print("Scaled false positive h, p, q", h, p, q)


def square_tail(bound, bits):
    """Dyadic binomial estimate allowing for excluded residues of the common power."""
    assert bound >= 1 << bits and bound > COUNT + 1
    return 2 * (arb(1) / bits + arb(1) / (bits + 1)) / (bound - COUNT - 1)


def moment_error(mean):
    """Transfer any [0,1]-valued success event using joint bounds to order 13."""
    tail = (2 * mean)**13 / factorial(13)
    difference = sum(2**(j - 1) * mean**j * comb(j, 2) /
                     (factorial(j) * (LIMIT - COUNT - j - 1)) for j in range(2, 13))
    return tail + difference


def model():
    low = arb(182) / 10**9
    high = arb(183) / 10**9
    outside_rate = arb(151) / 10**9
    rough = arb.const_euler().exp() * arb(STOP).log() / arb(2).log()
    assert low < rough / (EXPONENT + 28) and rough / (EXPONENT - 256) < high
    assert arb.const_euler().exp() * 28 / (EXPONENT - LOSS) < outside_rate

    tail = square_tail(STOP, 34)
    clean_loss = ELIGIBLE * tail
    pairs = comb(ELIGIBLE, 2) * tail**2
    conditioned = ELIGIBLE * (high * tail + tail**2 / 2 + tail / STOP**2
                              + square_tail(1 << 128, 128))
    print("Any clean repeated prime, pair moment and conditional raw false hit",
          float(clean_loss), float(pairs), float(conditioned))

    clean_mean = ELIGIBLE * high
    direct = 1 - (1 - low)**ELIGIBLE - moment_error(clean_mean) - clean_loss
    assert direct > arb("0.582")
    print("Per-label raw filter floor and seconds",
          float(direct), (YEAR - SETUP - 2 * PROOF) / ELIGIBLE)

    no_outside = (1 - outside_rate)**OUTSIDE * (1 - high)**SPECIAL
    mean = clean_mean + SPECIAL * high + OUTSIDE * outside_rate
    error = moment_error(mean)
    square_loss = (ELIGIBLE + SPECIAL) * tail + OUTSIDE * square_tail(LIMIT, 28)
    for questions, slots in ((QUESTIONS, FINALISTS), (23, 1)):
        blocks = schedule(ELIGIBLE, questions, slots)
        odd = [(1 - (1 - 2 * low)**size) / 2 for size in blocks]
        any_odd = 1 - prod(1 - value for value in odd)
        comparison = (any_odd - odd[0]) * no_outside + odd[0] * no_outside.sqrt()
        floor = comparison - error - square_loss
        assert floor > arb("0.501")
        print("Block sizes", blocks)
        print("Clean odd block, no outside hits, safe-event comparison",
              float(any_odd), float(no_outside), float(comparison))
        print("Joint allowance, repeated-prime allowance, unmasked discovery floor",
              float(error), float(square_loss), float(floor))
        time_left = YEAR - SETUP - (slots + 1) * PROOF
        print("Filter seconds and seconds per answer", time_left, time_left / questions)

    addressed = 13 * (1 << 18)
    upper = 1 - (1 - high)**addressed + moment_error(addressed * high)
    assert upper < arb("0.465")
    print("18-answer terminal-list upper bound", float(upper))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    raw_controls()
    exhaustive()
    model()
    archive_controls()
    print("CPU seconds", round(process_time() - start, 4))
