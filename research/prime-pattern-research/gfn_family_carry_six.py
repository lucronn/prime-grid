"""Transfer the exact combined carry in six words, with a new rounding rule."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import prod
from random import Random

from flint import ctx

from gfn_discovery_parity_bridge import Bridge
from gfn_discovery_parity_check import (
    CELLS, GUARD, LOW, Plan, R, center, field_bounds, nearest, recover, shift, square, value,
)
from gfn_family_carry_probe import (
    DRAW, certificate, displacements, dots, plan, probes, residuals,
)


HEAD = 1 << 40
PROJECTION = 1 << 80
AUX = 1 << 34
SLOPE = 11_000_000
BANKS = ((0, 1, 2, 3), (2, 3, 4, 5))


def limits(fixed):
    """Uniform bounds independent of any experiment's supplied digits."""
    t = prod(fixed)
    b_bound = GUARD * t + 65
    # t_j are centered, all six contribute to finding the unscaled level.
    lift_error = F(sum(q // 2 for q in fixed), 2 * HEAD)
    assert b_bound / t + lift_error < 1
    assert 3 * (65 + b_bound / LOW) + 2 < SLOPE
    record = []
    for group in combinations(fixed, 4):
        p = prod(group)
        gap = F(1, 2) + 6 * F(sum(q // 2 for q in group), 2 * HEAD)
        q_limit = 6 * b_bound / p + gap
        assert q_limit < 2**63 - 1
        recovery = gap / 2 + F(SLOPE, p) + F(sum(q // 2 for q in group), 2 * AUX)
        rounding = (F(5 * max(fixed), 2**49) + q_limit / (2 * PROJECTION)
                    + gap * p / (2 * LOW) + F(SLOPE + 2, LOW - 1))
        assert recovery < F(1, 2) and rounding < F(4, 65536)
        record.append((gap, q_limit, recovery, rounding))
    print("15 banks, worst head error, magnitude ceiling, recovery, projection error",
          *(float(max(values)) for values in zip(*record, strict=True)))


class Packet:
    def __init__(self, p, group):
        self.q = p.fixed
        self.group = group
        self.p = prod(self.q[i] for i in group)
        self.d = p.t // self.p
        self.c = p.radix
        self.ratio = nearest(self.p * PROJECTION, 2 * self.c)
        self.lift = [nearest(HEAD, q) for q in self.q]
        self.weights = [nearest(HEAD * self.d, q) for q in self.q]
        self.local = {a: [nearest(a * part << 48, p.s) for part in p.parts] for a in (1, 3)}
        self.parts = [self.p // self.q[i] for i in group]
        self.recip = [nearest(AUX, self.q[i]) for i in group]
        k = [c // (p.t // q) for c, q in zip(p.cofactors, self.q, strict=True)]
        self.decode = [f * pow(R, -1, q) % q for f, q in zip(k, self.q, strict=True)]
        self.inverse = [pow(d, -1, self.q[i]) for i, d in zip(group, self.parts, strict=True)]

    def early(self, sent, a):
        # sent_j = R*b/(k_j*T_j) in field j. Only sent_0 has tagged parity.
        terms = [center(x * w, q) for x, w, q in zip(sent, self.decode, self.q, strict=True)]
        parity = (sent[0] ^ sum(terms)) & 1
        near = dots(terms, self.lift) + HEAD * parity
        level = parity - 2 * nearest(near, 2 * HEAD)
        estimate = level * (self.d * HEAD) + dots(terms, self.weights)
        quotient = nearest(2 * a * estimate, HEAD)
        assert -(1 << 63) < quotient < 1 << 63
        return quotient, terms

    def slope(self, words, a, previous, draw):
        assert 4 <= draw <= 65532 and draw % 8 == 4
        projection = (dots(words[:5], self.local[a]) << 32) + previous * self.ratio
        return (projection + (draw << 64)) >> 80

    def late(self, terms, a, h):
        return [center(a * self.d * terms[i] + inv * h, self.q[i])
                for i, inv in zip(self.group, self.inverse, strict=True)]

    def receive(self, quotient, residues):
        # The two head words determine which multiple of the product to add.
        level = nearest(quotient * (AUX // 2) - dots(residues, self.recip), AUX)
        return level * self.p + dots(residues, self.parts)

    def transfer(self, quotient, late):
        packed = quotient.to_bytes(8, "little", signed=True)
        packed += b"".join(x.to_bytes(4, "little", signed=True) for x in late)
        assert len(packed) == 24
        head = int.from_bytes(packed[:8], "little", signed=True)
        words = [int.from_bytes(packed[i:i+4], "little", signed=True) for i in range(8, 24, 4)]
        return self.receive(head, words)


def execute(codec, p, a, raw, inverse, draws, stats, *, faults=False):
    messages = [p.transport(row, x & 1, stats) for x, row in zip(raw, inverse, strict=True)]
    heads, terms = zip(*(codec.early(sent, a) for _, _, sent in messages), strict=True)
    slopes = [codec.slope(row, a, q, draw) for row, q, draw in zip(inverse, shift(heads), draws, strict=True)]
    packets = [codec.late(t, a, h) for t, h in zip(terms, slopes, strict=True)]
    incoming = []
    for i, (q, words, h) in enumerate(zip(heads, packets, slopes, strict=True)):
        carry = codec.transfer(q, words)
        r = messages[i][0]
        b, rem = divmod(raw[i] - r, p.s)
        assert rem == 0 and abs(h) < SLOPE and carry == a * b + h
        assert abs(q * codec.p - 2 * a * b) < codec.p
        assert codec.receive(-q, [-v for v in words]) == -carry
        if faults:
            for j in range(4):
                corrupted = words.copy()
                corrupted[j] ^= 1
                assert codec.receive(q, corrupted) != carry
            for bit in (1, 32):
                assert codec.receive(q ^ (1 << bit), words) != carry
            stale = codec.late(terms[i], a, h + 1)
            assert codec.receive(q, stale) == carry + 1
            stats["altered fields"] += 7
        incoming.append(carry)
    digits = []
    for i, prior in enumerate(shift(incoming)):
        exact = a * p.d * messages[i][0] + prior
        digit = exact - p.radix * slopes[i]
        assert abs(digit) <= p.radix
        digits.append(digit)
    assert value(digits, p.radix) == a * p.d * value(raw, p.radix) % (p.radix**len(raw) + 1)
    if faults and incoming[-1]:
        wrong = [digits[0] + 2 * incoming[-1], *digits[1:]]
        assert value(wrong, p.radix) != value(digits, p.radix)
        stats["wrong seam"] += 1
    stats["positions"] += len(raw)
    return digits


def centered(p, raw):
    return [[center(x * t * pow(d, -1, q), q) for q, d, t, _ in p.fields] for x in raw]


def runs(p, words, stats):
    n = 32
    rng = Random(20261224183 + p.d)
    bound = int(GUARD * p.s * p.t)
    c = p.radix
    modulus = c**n + 1
    bridge = Bridge(p)
    powers = (1, 3, 3, 1, 3, 1, 1, 3)
    starting = [bound, -bound, bound - 1, 1 - bound, 0, 1, -1]
    starting += [rng.randint(-bound, bound) for _ in range(n - len(starting))]
    draws = [4, 65532] + [4 + 8 * rng.randrange(8192) for _ in range(n - 2)]
    for a in (1, 3):
        choices = [Packet(p, bank) for bank in BANKS]
        digits = [execute(obj, p, a, starting, centered(p, starting), draws, stats, faults=True)
                  for obj in choices]
        exact = a * p.d**2 * value(starting, c) % modulus
        for factor in powers:
            exact = factor * pow(exact, 2, modulus) % modulus
            for j, codec in enumerate(choices):
                before = digits[j]
                image = [[x * scale % q for x in before] for q, _, _, scale in p.fields]
                raw = square(before)
                assert max(map(abs, raw)) <= bound
                rows = recover(raw, image, p.fields, words, rng, stats)
                for row in rows:
                    stats["noncentered"] += sum(2 * abs(v) > q for v, (q, *_) in zip(row, p.fields, strict=True))
                digits[j] = execute(codec, p, factor, raw, rows, draws, stats)
                assert p.d * value(digits[j], c) % modulus == exact
                assert value(bridge.export(digits[j]), c) == exact
                stats["connected squares"] += 1


def replay():
    pool, fixed, words = field_bounds()
    limits(fixed)
    stats = Counter()
    for d, indices in CELLS.items():
        runs(Plan([pool[i] for i in indices], fixed, d, stats), words, stats)
    control = plan()
    runs(control, words, stats)
    codec = Packet(control, BANKS[0])
    shifts = displacements(control)
    for a in (1, 3):
        basis = certificate(control, a)
        data = residuals(control, a)
        for _, _, left, right in probes(control, a, data, basis, shifts):
            responses = []
            for old, _, sample in (left, right):
                raw = sample[-1]
                new = execute(codec, control, a, raw, centered(control, raw), [DRAW] * 5, stats)
                responses.append(new[3:])
                stats["changed representation"] += old != new[3:]
            assert responses[0] == responses[1]
            stats["merged pairs"] += 1
    assert stats["noncentered"] and stats["wrong seam"] and stats["merged pairs"] == 526
    assert stats["changed representation"] == 526
    # A half-way quotient perturbation can misidentify the multiple of P.
    assert codec.receive(0, [0] * 4) == 0
    assert codec.receive(1, [0] * 4) == codec.p
    print("Six-word checks", dict(stats))


if __name__ == "__main__":
    if not __debug__ or ctx.threads != 1:
        raise RuntimeError("Use one thread with assertions")
    replay()
