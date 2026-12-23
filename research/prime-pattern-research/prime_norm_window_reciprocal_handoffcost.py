"""Independent D=1 split-strip replay and three-field square accounting."""

from collections import Counter
from decimal import Decimal
from random import Random

from flint import fmpz_poly

from prime_norm_window_reciprocal_aligned import Calendar, R_UNIT, early, unit_fold
from prime_norm_window_reciprocal_sixteenfold import B, H, U, convolve, limbs, value
from prime_norm_window_reciprocal_sixteenjitter import Q, table
from prime_norm_window_reciprocal_unitcost import (
    COLUMN_FENCES, GROUP, M, N_UNIT, PAD, ROWS, STRIPS, W, Square, fused, staged, transforms,
)
from prime_norm_window_wheel_quarticramp import BATCHES, calendar as quartic_years


MASK = (1 << 32)-1


def pack(shorts):
    """Four low words plus two 20-bit pairs, or 16 lows and five high words."""
    assert len(shorts) in (4, 16)
    step = 20 if len(shorts) == 4 else 32
    bits = 0
    for j, x in enumerate(shorts):
        assert -32768 <= x <= 2*B+32765
        bits |= ((x >> 32) & 1023) << (10*j)
    lows = [x & MASK for x in shorts]
    return lows+[(bits >> j) % (1 << step) for j in range(0, 10*len(shorts), step)]


def unpack(words, count):
    step = 20 if count == 4 else 32
    bits = sum(x << (step*j) for j, x in enumerate(words[count:]))
    out = []
    for j, x in enumerate(words[:count]):
        code = (bits >> (10*j)) & 1023
        out.append(x+((-1 if code == 1023 else code) << 32))
    return out


def signed(x, width):
    bias = 1 << (width-1)
    return (x+bias) % (2*bias)-bias


class State:
    def __init__(self):
        self.pending = [0]*4
        self.high = [0]*4
        self.history = [0]*16
        self.carry = [(0, 0, 0)]*2

    def save(self):
        pairs = [((x+32768) ^ 32768) | ((h & 65535) << 41)
                 for x, h in zip(self.pending, self.high)]
        pairs.extend((x % (2*B)) | ((h & 4095) << 41) | ((shift & 3) << 53)
                     for x, h, shift in self.carry)
        words = [z for x in pairs for z in (x & MASK, x >> 32)]+pack(self.history)
        assert len(words) == 33 and all(0 <= x <= MASK for x in words)
        return words

    @classmethod
    def load(cls, words):
        state = cls()
        pairs = [words[j]+(words[j+1] << 32) for j in range(0, 12, 2)]
        state.pending = [((x % (2*B)) ^ 32768)-32768 for x in pairs[:4]]
        state.high = [signed(x >> 41, 16) for x in pairs[:4]]
        state.carry = [(signed(x, 41), signed(x >> 41, 12), signed(x >> 53, 2))
                       for x in pairs[4:]]
        state.history = unpack(words[12:], 16)
        return state

    def shorten(self, raw):
        short = [x % B+p for x, p in zip(raw, self.pending)]
        self.pending = [(x >> 40) % B+h for x, h in zip(raw, self.high)]
        self.high = [x >> 80 for x in raw]
        return short

    def pair(self, short, taps, factor, counts, needed=True):
        w, b, c, v = short
        outer = [w, v]+self.history
        self.history = outer[:16]
        if needed:
            counts["pairs"] += 1
            f = b-v-sum(x*u for x, u in zip(outer[::2], taps))
            g = c-w-sum(x*u for x, u in zip(outer[1::2], taps))
            return factor*f, factor*g

    def step(self, half, y, theta):
        pending, high, shift = self.carry[half]
        q, lo = divmod(y+H, B)
        h, mid = divmod(q+H, B)
        t = lo-H+pending
        alpha = (t+theta)//B
        self.carry[half] = mid-H+high, h, alpha
        return t-B*alpha+shift, t

    def seam(self, taps, factor, counts):
        middle = self.carry[0]
        v = self.carry[1][2]
        spill, k = [], []
        for _ in range(10):
            f, g = self.pair(self.shorten([0]*4), taps, factor, counts)
            spill.append(f)
            k.append(self.step(1, g, H)[1])
        k.extend(self.step(1, 0, H)[1] for _ in range(2))
        k[0] += v
        assert k[-2:] == [0, 0]
        upper = [a-b for a, b in zip(spill+[0]*10, convolve(k, taps))]
        state = State()
        state.carry[1] = middle
        return state, [-x for x in k]+[0]*8, upper


def split(raw, theta, u, factor, width, strip, span, head=13, origin_head=23):
    """A span ends in one cold strip. Span one is a separate repair pass."""
    m = len(theta)//2
    assert m % width == width % (strip*span) == 0 and strip >= 32
    assert len(raw) == 4*m-1 and theta[-1] == H
    taps = limbs(u, 9)
    out = [None]*(2*m)
    counts = Counter()
    heads, tails = {}, {}
    padded = raw+[0]
    starts = range(0, m, strip*span)

    def visit(state, i, short, edits=None, *, emit=True, needed=True):
        pair = state.pair(short, taps, factor, counts, needed)
        if pair is None:
            return
        for half, y in enumerate(pair):
            if edits and i < 20:
                y += edits[half][i]
            j = i+half*m
            digit, _ = state.step(half, y, theta[j])
            if emit:
                assert out[j] is None
                out[j] = digit

    # Evaluate all cold strips in reverse, then all remaining work in
    # forward order. No consumer may depend on any other consumer.
    for start in reversed(starts):
        first = start+(span-1)*strip
        state = State()
        stop = head if first else origin_head
        heads[first] = []
        for j in range(strip):
            i = first+j
            short = state.shorten(padded[i::m])
            if j < stop:
                packet = pack(short)
                assert len(packet) == 6 and unpack(packet, 4) == short
                heads[first].append(packet)
            visit(state, i, short, emit=j >= stop, needed=j >= 10)
        tails[first] = state.save()
        assert state.__dict__ == State.load(tails[first]).__dict__
    for start in starts:
        # The preceding cold strip of column zero is on the previous row.
        state = State.load(tails[(start-strip) % m])
        edits = None
        if not start:
            state, low, high = state.seam(taps, factor, counts)
            edits = low, high
        first = start+(span-1)*strip
        for i in range(start, first):
            visit(state, i, state.shorten(padded[i::m]), edits)
        for j, packet in enumerate(heads[first]):
            short = unpack(packet, 4)
            if j < 2:
                correction = state.pending if j == 0 else state.high
                short = [x+y for x, y in zip(short, correction)]
            visit(state, first+j, short, edits)
        # The stale shortening state is discarded after this head.
    assert None not in out
    counts["handoffs"] = len(tails)
    counts["packets"] = sum(map(len, heads.values()))
    assert counts["pairs"] == m-10*len(tails)+counts["packets"]+10
    return out, counts


def replay():
    rng = Random(166_133_760)
    total = Counter()
    for width, factor, u in ((256, 1, 3), (256, 6, U), (512, 3, 3+6*rng.randrange(2**357))):
        m = 2*width
        theta = table(rng, m)
        theta[-1] = H
        if factor == 6:
            cap = Q//2
            raw = [rng.randrange(-cap, cap+1) for _ in range(4*m-1)]
            for j in range(0, 4*m, 32):
                raw[j], raw[j+1] = cap, -cap
        else:
            row = [rng.randrange(1-B, B) for _ in range(2*m)]
            raw = list(map(int, (fmpz_poly(row)**2).coeffs()))
            raw.extend([0]*(4*m-1-len(raw)))
            assert value(raw) == value(row)**2
        expected = unit_fold(raw, m, u, factor, theta)
        for strip in STRIPS:
            for span in (1, 2, 4):
                if span*strip > width:
                    continue
                out, counts = split(raw, theta, u, factor, width, strip, span)
                assert out == expected
                total.update(counts)
                total["cases"] += 1
                total["digits"] += len(out)
    print("handoff checks", dict(total))

    # A missing high carry at head position one changes the high of F[9],
    # then alpha[11], and finally the digit at 12.
    m = 128
    theta = table(rng, m)
    theta[-1] = H
    raw = [0]*(4*m-1)
    i = 64
    raw[i-1], raw[i+1], raw[m+i+11] = B*B, H+1, B-theta[i+11]
    expected = unit_fold(raw, m, U, 1, theta)
    good, _ = split(raw, theta, U, 1, 128, 64, 2)
    bad, _ = split(raw, theta, U, 1, 128, 64, 2, head=12)
    assert good == expected and bad[i+12] == good[i+12]+1

    # G[m+7] = -1 gives a nonzero correction at upper site 15.
    raw = [0]*(4*m-1)
    raw[4*m-2] = B
    u = B**8+5
    expected = unit_fold(raw, m, u, 1, theta)
    good, _ = split(raw, theta, u, 1, 128, 64, 1, origin_head=21)
    bad, _ = split(raw, theta, u, 1, 128, 64, 1, origin_head=13)
    assert good == expected and good[m+15] == 1 and bad[m+15] == 0
    print("directed failures", i+12, m+15)


def cost(strip, span, shared):
    """One cold strip per span, with the origin repair extended for span one."""
    groups = W//strip
    assert strip in STRIPS and groups % span == 0
    visits = ROWS*groups
    handoffs = visits//span
    extra = 10 if span == 1 else 0
    pairs = M+3*handoffs+10+extra
    transfer = 8*(111*handoffs+6*extra)
    # Skip the first cold level word. Repair reads offsets 0 and 8 and
    # reuses the preceding warm jitter exactly when they share a tile.
    metadata = (1+strip//8)*visits-handoffs
    reload = span == 1 or strip == GROUP
    metadata += (2+reload)*handoffs+int(span == 1)
    for end in range(span*strip, W+1, span*strip):
        first = end-strip
        assert reload == (span == 1 or (first-1)//GROUP != first//GROUP)
    logical = 48*PAD+16*N_UNIT+1920+transfer+8*metadata
    plan = Square(shared, 4*M, 18*pairs+108, logical)
    cold = COLUMN_FENCES*strip+strip-13
    warm = (COLUMN_FENCES+1)*(span-1)*strip+26
    print("width span groups/dispatch state bytes metadata bytes cold/warm barriers taps bytes with roots",
          strip, span, groups//span, transfer, 8*metadata, cold, warm, plan.taps,
          plan.logical, plan.with_roots)
    return plan


def sectors(shift):
    return sum(len({((i+shift) % ROWS)//8 for i in range(j, min(j+32, ROWS))})
               for j in range(0, ROWS, 32))


def quartic_queues():
    """Freeze release counts so cost checks do not require a temporary sieve file."""
    uniform = []
    previous = 0
    for end, used, quota in BATCHES:
        uniform.append((57, end, used-previous, quota))
        previous = used
    yield "TF57", uniform, 763_508_381_758_259

    mixed = [(52, 2, 50_385, 50_385), (56, 6, 93_278, 93_278)]
    ends = (11, 16, 22, 28, 34, 41, 48, 56, 64, 72, 81, 90, 99, 107, 113, 117, 119)
    quotas = (110_626, 219_753, 348_795, 475_213, 599_749, 741_252, 880_255, 1_036_200,
              1_188_609, 1_337_665, 1_502_082, 1_659_235, 1_809_940, 1_938_651,
              2_031_839, 2_092_398, 2_122_547)
    previous = 0
    for end, quota in zip(ends, quotas, strict=True):
        used = min(quota, 2_119_325)
        mixed.append((58, end, used-previous, quota))
        previous = used
    assert sum(batch[2] for batch in mixed) == 2_262_988
    yield "TF52/56/58", mixed, 753_925_801_140_452


def crossover(plan, calendar, name, queue, expected):
    years, *_, squares = quartic_years(queue, .8)
    assert squares == expected
    limit = int(years*Decimal("365.25"))
    print(name, "modeled years and whole days", years, limit)
    for relative in (Decimal(1), Decimal(".95")):
        ticks, slots = calendar.threshold(limit, relative)
        assert calendar.days(ticks, relative) == (limit, slots)
        print("relative yield, ms, attempts, adjacent probabilities, logical GB/s, Gproducts/s",
              relative, ticks/early.MS, slots,
              *(f"{calendar.score(limit, t, relative)[0]:.12f}" for t in (ticks, ticks+1)),
              round(10*plan.logical/ticks, 3), round(10*plan.reconstructed.products/ticks, 3))


def compare():
    _, shared, inverse = transforms()
    unit = staged(M, shared, shared=True, top=0)
    assert unit.logical == 1_352_289_740
    baseline = {strip: fused(strip, shared, inverse) for strip in STRIPS}
    for strip in STRIPS:
        for span in (1, 2, 4, 8):
            plan = cost(strip, span, shared)
            assert plan.reconstructed.products == 1_184_268_288
            assert plan.reconstructed.adds == 2_549_809_152
            if strip == 64 and span == 2:
                assert plan.logical == 971_961_216 and plan.with_roots == 3_467_899_776
                assert plan.taps == 76_512_672
                calendar = Calendar(R_UNIT)
                for name, queue, expected in quartic_queues():
                    crossover(plan, calendar, name, queue, expected)
                groups = W//(2*strip)
                writes = 111*groups*sectors(0)
                reads = writes+33*(sectors(-1)-sectors(0))
                assert (sectors(0), sectors(-1)) == (127, 159)
                print("allocated record bytes, 32-byte record sectors in bytes",
                      4*111*1024*groups, 32*(writes+reads))
                for name, other in (("staged", unit), *baseline.items()):
                    print("saving vs", name, "logical, with roots, products, taps",
                          f"{1-plan.logical/other.logical:.5%}",
                          f"{1-plan.with_roots/other.with_roots:.5%}",
                          f"{1-plan.reconstructed.products/other.reconstructed.products:.5%}",
                          f"{1-plan.taps/other.taps:.5%}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Checks require assertions")
    replay()
    compare()
