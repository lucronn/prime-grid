"""Share one certified 16-bit word between scaled export and fresh midpoint rounding."""

from collections import Counter
from fractions import Fraction
from random import Random

import gfn_discovery_direct_budget as budget
from gfn_discovery_direct_gain import FIXED, HIGH, LOW, N, R, TABLE, center, nearest, shift, square, value
from gfn_discovery_direct_short import ShortPlan
from gfn_discovery_scale_bridge import Adapter, INPUT, ORDINARY, REPLAY, dot

BINS = TABLE//8
PARITY = 1 << 15
TOLERANCE = 8+16*(budget.ERROR+1)


def pack(tau):
    if abs(tau) > BINS:
        raise ValueError("threshold outside signed interval")
    payload = tau+BINS
    return payload | ((payload.bit_count() & 1) << 15)


def unpack(word):
    if not 0 <= word < 2*PARITY or word.bit_count() & 1:
        raise ValueError("damaged threshold")
    tau = (word & (PARITY-1))-BINS
    if abs(tau) > BINS:
        raise ValueError("threshold outside signed interval")
    return tau


def correction(tau):
    return (tau+8) >> 4


def outgoing(tau, draw):
    if not 4 <= draw <= TABLE-4 or draw % 8 != 4:
        raise ValueError("invalid midpoint")
    return (tau+(draw >> 3)) >> 13


class Export:
    def __init__(self, p):
        self.p = p
        self.parts = [p.s//q for q in p.variable]
        self.reciprocals = [nearest(1 << 36, q) for q in p.variable]
        self.first = [center(pow(z*m, -1, q), q) for z, m, q in
                      zip(p.scale[:5], self.parts, p.variable, strict=True)]
        f = FIXED[0]
        self.last = [center(-pow(q, -1, f), f) for q in p.variable]
        self.last.append(center(pow(p.s*p.scale[5], -1, f), f))
        self.export_rows = Adapter(p).export_rows
        self.checker = budget.Check(p)
        self.adjustment = {(h, v): [center((v-p.radix*h)*z, q)
                                    for z, q in zip(p.scale, p.primes, strict=True)]
                           for h in (-1, 0, 1) for v in (-1, 0, 1)}

    def stage(self, words):
        p = self.p
        t = [center(w*m, q) for w, m, q in zip(words[:5], self.first, p.variable, strict=True)]
        k = center(dot([*t, words[5]], self.last), FIXED[0])
        assert abs(k) <= 514
        tau = 16*k+((dot(t, self.reciprocals)+(1 << 31)) >> 32)
        b = correction(tau)-k
        assert abs(b) <= 3
        return pack(tau), [*t, -b]

    def ordinary(self, terms, incoming):
        return [(dot(terms, row)+incoming) % q
                for row, q in zip(self.export_rows, REPLAY, strict=True)]

    def verify(self, words, plain, code, incoming, counts, *, internal=False):
        tau = unpack(code)
        c = correction(tau)
        # The ordinary validator checks its z range before this extra test.
        if not self.checker.verify(words, plain, c, incoming, counts,
                                   skip="edge" if internal else None):
            return False
        # Recompute the same z independently here. The fused implementation
        # can use the signed word already produced in that range check.
        terms = [center(w*r, q) for w, r, q in zip(plain[:6], INPUT, ORDINARY, strict=True)]
        z = center(dot(terms, budget.WEIGHTS), budget.WORD)
        limit = self.checker.limit
        residual = (tau-16*c)*limit-16*z
        assert abs(residual) < 1 << 63
        if 8*(abs(residual)+TOLERANCE) >= 7*limit:
            return False
        if internal and abs(tau) == BINS:
            return abs(z) > budget.ERROR+1 and (z > 0) != (c > 0)
        return True

    def refresh(self, words, h, incoming):
        row = []
        for w, a, q in zip(words, self.adjustment[h, incoming], self.p.primes, strict=True):
            w += a
            assert abs(w) < 1 << 31
            if w >= q:
                w -= q
            elif w <= -q:
                w += q
            assert abs(w) < q
            row.append(w)
        return row


def bounds():
    largest = (2*R-1)//7
    error = Fraction(1, 2)+Fraction(5*(largest//2), 2*R)
    assert error < Fraction(6, 7)
    low = 512*LOW*budget.WORD//budget.MODULUS
    high = 512*HIGH*budget.WORD//budget.MODULUS
    assert (Fraction(7, 8)-error)*low > error+2*TOLERANCE
    assert low//128 > 2*budget.ERROR+4
    assert 8*(24*high+TOLERANCE) < 1 << 63 and 25*largest < 16*(1 << 31)
    assert BINS*(high+1) < 512*LOW-1
    assert 5*(largest//2)**2+largest*(largest//2) < 1 << 63
    assert 5*((1 << 36)+largest//2)//2+(1 << 31) < 1 << 38
    print("Producer error upper, verifier allowance, minimum limit, clearance",
          float(error), TOLERANCE, low, float((Fraction(7, 8)-error)*low/(error+2*TOLERANCE)))


def coding():
    count = 0
    for tau in range(-BINS, BINS+1):
        word = pack(tau)
        assert unpack(word) == tau
        for j in range(16):
            try:
                unpack(word ^ (1 << j))
            except ValueError:
                count += 1
            else:
                raise AssertionError("single-bit error escaped")
    for word in (0x7ffe, 0x8001+2**16, -1):
        try:
            unpack(word)
        except ValueError:
            continue
        raise AssertionError("invalid code accepted")
    for draw in (0, 1, 8, 65535, 65540, -4):
        try:
            outgoing(0, draw)
        except ValueError:
            continue
        raise AssertionError("invalid draw accepted")
    assert outgoing(1, TABLE-4) == 1 and outgoing(-BINS, 12) == -1
    assert correction(8) == 1 and correction(-8) == 0
    print("Single-bit changes rejected", count)


def encode(p, digit):
    return [center(digit*z, q) for z, q in zip(p.scale, p.primes, strict=True)]


def check_floor(p, digit, tau, draw, counts):
    assert 8*abs(tau*p.s-16*digit) < 7*p.s
    h = outgoing(tau, draw)
    # Half of the discrepancy suffices to realize this floor, strictly
    # inside the original midpoint perturbation interval.
    lhs = 16*digit+(2*(draw >> 3)+1+tau)*p.s
    assert lhs//(2*BINS*p.s) == h and abs(h) <= 1
    assert abs(digit-h*p.radix) < p.radix
    exact = (digit*TABLE+draw*p.radix)//(TABLE*p.radix)
    counts["delta "+str(h-exact)] += 1
    return h


def thresholds(codec):
    p = codec.p
    counts = Counter()
    # The cuts repeat up to translation by S every 16 bins. Check all
    # physical bins with the same 32 residue patterns on both signs.
    cache, examples = {}, {}
    for j in range(BINS):
        draw = 8*j+4
        for base in (0, p.radix):
            cut = base-(p.radix*draw+TABLE-1)//TABLE
            for e in (cut, cut+1):
                k, rem = divmod(e, p.s)
                if rem not in cache:
                    code, _ = codec.stage(encode(p, rem))
                    cache[rem] = unpack(code)
                tau = 16*k+cache[rem]
                assert abs(tau) <= BINS
                h = check_floor(p, e, tau, draw, counts)
                exact = (TABLE*e+draw*p.radix)//(TABLE*p.radix)
                if h != exact:
                    examples.setdefault(h-exact, (e, draw))
    assert len(cache) == 32
    assert counts["delta 1"] and counts["delta -1"] and sum(counts.values()) == 4*BINS
    print("Crossings", p.s, dict(counts))
    return [examples[-1], examples[1]]


def challenge(codec, counts):
    p = codec.p
    words = encode(p, 0)
    plain = [0]*12
    # Here the implied digit is zero. A threshold one bin away could
    # push the first output beyond the radius after a predecessor of -1.
    assert codec.checker.verify(words, plain, 0, 0, counts)
    for tau in (-1, 1):
        assert not codec.verify(words, plain, pack(tau), 0, counts)
    for sign in (-1, 1):
        words = encode(p, sign*(p.radix+1))
        plain = [(sign*512) % q for q in REPLAY]
        code, _ = codec.stage(words)
        assert unpack(code) == sign*BINS
        assert codec.checker.verify(words, plain, sign*512, 0, counts, skip="edge")
        assert not codec.verify(words, plain, code, 0, counts)
    for tau in (0, 1):
        e = (p.s-1)//32
        assert codec.verify(encode(p, e), [512*e % q for q in REPLAY], pack(tau), 0, counts)
    assert outgoing(0, TABLE-4) != outgoing(1, TABLE-4)


def internal_check(codec, row, counts):
    code, terms = codec.stage(row)
    for previous in (-512, 0, 512):
        plain = codec.ordinary(terms, previous)
        assert codec.verify(row, plain, code, previous, counts, internal=True)
        counts["internal"] += 1


def ring(codec, rng, counts, examples):
    p, b = codec.p, codec.p.radix
    digits = [b, -b, 0, -1, 1, b-1, 1-b]
    images = [encode(p, e) for e in digits]
    for j, q in enumerate(p.variable):
        for sign in (-1, 1):
            word = sign*(17*q//16)
            digit = center(word*pow(p.scale[j], -1, q), q)
            row = encode(p, digit)
            row[j] = word
            images.append(row)
            digits.append(digit)
    for _ in range(46):
        digit = rng.randint(-b, b)
        row = encode(p, digit)
        for j, q in enumerate(p.primes):
            if row[j] and rng.getrandbits(1):
                row[j] += q if row[j] < 0 else -q
        digits.append(digit)
        images.append(row)
    digits.append(-b)
    images.append(encode(p, -b))
    for i, (digit, _) in enumerate(examples, 17):
        digits[i] = digit
        images[i] = encode(p, digit)
    assert len(digits) == 64
    codes, taps = zip(*(codec.stage(row) for row in images), strict=True)
    carries = [correction(unpack(code)) for code in codes]
    previous = shift(carries)
    assert previous[0] == 512
    plain = [codec.ordinary(t, v) for t, v in zip(taps, previous, strict=True)]
    for i in range(len(digits)):
        row, x, v = images[i], plain[i], previous[i]
        assert codec.verify(row, x, codes[i], v, counts)
        assert budget.reference(p, row, x, carries[i], v) == digits[i]
        if i:
            continue
        assert not codec.verify(row, x, codes[i], -v, counts)
        for target, primes in ((row, p.primes), (x, REPLAY)):
            for j, q in enumerate(primes):
                old = target[j]
                target[j] = (old+1) % q
                assert not codec.verify(row, x, codes[i], v, counts)
                target[j] = old
                counts["word faults"] += 1
    # Draw only after the complete image and all thresholds have passed.
    draws = [rng.randrange(BINS)*8+4 for _ in digits]
    for i, (_, draw) in enumerate(examples, 17):
        draws[i] = draw
    hs = [check_floor(p, d, unpack(code), draw, counts)
          for d, code, draw in zip(digits, codes, draws, strict=True)]
    exact = [(e*TABLE+u*b)//(TABLE*b) for e, u in zip(digits, draws, strict=True)]
    assert all(hs[i] != exact[i] for i in range(17, 17+len(examples)))
    after = []
    for e, row, h, v in zip(digits, images, hs, shift(hs), strict=True):
        new = e-b*h+v
        result = codec.refresh(row, h, v)
        assert abs(new) <= b
        assert all((w-new*z) % q == 0 for w, z, q in zip(result, p.scale, p.primes, strict=True))
        internal_check(codec, result, counts)
        after.append(new)
    assert value(after, b) == value(digits, b)
    assert value([after[0]+2*hs[-1], *after[1:]], b) != value(digits, b)
    assert len(after) == 64 and N == 2**21
    expected = 512*p.a*value(digits, b)**2 % (b**len(after)+1)
    continued, image = p.step(square(after), draws, rng, counts)
    assert value(continued, b) == expected
    for row in image:
        internal_check(codec, row, counts)
    if examples:
        control = [d-b*h+v for d, h, v in zip(digits, exact, shift(exact), strict=True)]
        assert after != control and value(after, b) == value(control, b)
        comparison, _ = p.step(square(control), draws, rng, Counter())
        assert value(comparison, b) == expected
    counts["rings"] += 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    bounds()
    coding()
    generator = Random(20261221511)
    targeted = Random(20261221512)
    stats = Counter()
    for s in (LOW, HIGH, budget.OVERLAP):
        for a in (1, 3):
            trial = Export(ShortPlan(s, a, raw=True))
            if a == 1:
                examples = thresholds(trial)
                challenge(trial, stats)
            ring(trial, generator, stats, [])
            ring(trial, targeted, stats, examples)
    print("Connected totals", dict(stats))
