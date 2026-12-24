"""Check shorter coefficient products and a shift-only final carry selector."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import prod
from random import Random

from flint import ctx

from gfn_discovery_parity_check import CELLS, GUARD, LOW, Plan, R, field_bounds, mont
from gfn_family_carry_probe import center, dots, nearest, plan
from gfn_family_carry_six import Packet, SLOPE, centered


def split(x):
    high = nearest(x, R)
    low = x - high * R
    assert -(R // 2) <= high < R // 2 and -(R // 2) <= low < R // 2
    return high, low


def constants(fixed, group, a):
    p = prod(fixed[i] for i in group)
    d = prod(fixed) // p
    weights = [nearest(a * d * R, q) for q in fixed]
    assert max(weights) < R**2
    assert all(w % R == 0 for i, w in enumerate(weights) if i not in group)
    error = F(sum(abs(q * w - a * d * R) for q, w in zip(fixed, weights, strict=True)), 2 * R)
    assert GUARD + F(65, p * d) + error / (a * d) < 1
    gap = F(1, 2) + 2 * error
    limit = 2 * a * (GUARD * d + F(65, p)) + gap
    assert limit < 2**63 - R
    peak = sum(w * (q // 2) for w, q in zip(weights, fixed, strict=True))
    assert max(peak, 3 * a * d * R) < 2**96
    assert (peak >= 2**95) == (a == 3)
    recovery = gap / 2 + F(SLOPE, p) + sum(F(fixed[i] - 2**30, 2**31) for i in group)
    projection = (F(5 * max(fixed), 2**49) + limit / 2**81 + gap * p / (2 * LOW)
                  + F(SLOPE + 2, LOW - 1))
    assert recovery < F(1, 2) and projection < F(4, 65536)
    return weights, (gap, recovery, projection, limit)


class Short(Packet):
    def __init__(self, p, group, a):
        super().__init__(p, group)
        self.a = a
        self.head_weights, _ = constants(self.q, group, a)
        self.k = [c * q // p.t for c, q in zip(p.cofactors, self.q, strict=True)]
        self.columns = []
        for i, (q, _, _, scale) in enumerate(p.fields):
            # Every output has its own local r term. The variable rows omit Ch.
            if i < 5:
                row = [a * p.d * p.parts[i]]
            else:
                row = [a * self.c * p.cofactors[i - 5] * pow(R, -1, q), -self.c]
            if i - 5 in group:
                row += [self.p // q]
            else:
                row += [*self.parts, self.p * R, self.p]
            self.columns.append([center(x * scale * R, q) for x in row])

    def first(self, sent):
        terms = [center(mont(x * k, q), q) for x, k, q in zip(sent, self.k, self.q, strict=True)]
        parity = (sent[0] ^ sum(terms)) & 1
        dot = dots(self.head_weights, terms)
        assert -(1 << 96) < dot < 1 << 96
        unit = self.a * self.d * R
        multiple = parity + 2 * (abs(dot) > (parity + 1) * unit)
        if dot > 0:
            multiple = -multiple
        quotient = (dot + multiple * unit + (1 << 30)) >> 31
        assert abs(quotient) < 2**63
        return quotient, terms

    def projection(self, row, previous, draw):
        hi, lo = split(previous)
        upper, lower = split(self.ratio)
        # Drop only the fraction below the high word of the low product.
        coarse = hi * upper
        residual = (coarse % 65536 + draw) * R + hi * lower + lo * upper + ((lo * lower) >> 32)
        residual += dots(row[:5], self.local[self.a])
        assert abs(residual) < 2**63
        h = (coarse >> 16) + (residual >> 48)
        assert h == self.slope(row, self.a, previous, draw)
        return h

    def complete(self, p, u, first, h, previous, words):
        correction = (((previous & 1) + 1) << 29) - sum(words)
        level = (previous >> 1) + (correction >> 30)
        out = []
        for i, (q, _, _, _) in enumerate(p.fields):
            inputs = [u[i]] if i < 5 else [first[i - 5], h]
            if i - 5 in self.group:
                inputs += [words[self.group.index(i - 5)]]
            else:
                inputs += [*words, *split(level)]
            numerator = dots(inputs, self.columns[i])
            assert abs(numerator) + (R // 2) * q < 2**63
            out.append(center(mont(numerator, q), q))
        return out, (level + sum(words)) & 1


def check(p, group, a, raw, rows, draws, stats):
    short = Short(p, group, a)
    base = Packet(p, group)
    messages = [p.transport(row, x % 2, stats) for row, x in zip(rows, raw, strict=True)]
    stages = []
    for i, (r, _, sent) in enumerate(messages):
        q, terms = short.first(sent)
        original, control = base.early(sent, a)
        assert terms == control
        if abs(dots(short.head_weights, terms)) >= 1 << 95:
            stats["need extra sign bit"] += 1
        b, rem = divmod(raw[i] - r, p.s)
        assert rem == 0 and abs(2 * a * b - q * short.p) < short.p
        stats["different early words"] += original != q
        stages.append((q, terms, b))
    heads = [-stages[-1][0]] + [s[0] for s in stages[:-1]]
    slopes = [short.projection(row, q, draw) for row, q, draw in zip(rows, heads, draws, strict=True)]
    for i, (r, first, _) in enumerate(messages):
        _, terms, b = stages[i - 1]
        words = short.late(terms, a, slopes[i - 1])
        h = a * b + slopes[i - 1]
        if i == 0:
            words, h = [-w for w in words], -h
        expected = a * p.d * r + h - p.radix * slopes[i]
        assert abs(expected) <= p.radix
        out, bit = short.complete(p, rows[i], first, slopes[i], heads[i], words)
        assert bit == expected % 2
        assert all((expected * scale - word) % q == 0
                   for word, (q, _, _, scale) in zip(out, p.fields, strict=True))
        stats["output words"] += len(out)
        stats["digits"] += 1


def prices():
    # 32-bit by 32-bit wide product counts for the specified scalar layout.
    # The first matrix and extra scaling at the two transform ends are shared.
    first = 2 + 6 * 3
    project = 5 + 4
    finish = 5 * 7 + 4 * 3 + 2 * 8
    paired = 3 + 5 * 4 + 4 * 3 + 2 * 5
    assert (finish, paired) == (63, 45)
    control = (71, 2 * 23 + 1)
    # Six narrow k products are charged as wide to preserve their high bits.
    common = first + 6 + project + 4 * 2
    ordinary = 2 * (6 + 6 + 4 + 11)
    for label, wide, narrow in (
        ("control", *control),
        ("40-bit", common + 6 + 4 * 3 + 2 + 4 + finish, ordinary),
        ("32-bit", common + 4 * 2 + 2 + finish, ordinary),
        ("32-bit paired estimate", common + 4 * 2 + 2 + paired, ordinary),
    ):
        print(label, "wide, ordinary, costs at 1 and 2", wide, narrow, wide + narrow, 2 * wide + narrow)


def audit():
    pool, fixed, _ = field_bounds()
    banks = list(combinations(range(6), 4))
    stats = Counter()
    for a in (1, 3):
        bounds = [constants(fixed, group, a)[1] for group in banks]
        print("a, worst quotient error, recovery, projection, quotient limit", a,
              *(float(max(col)) for col in zip(*bounds, strict=True)))
    rng = Random(20261224191)
    plans = [Plan([pool[i] for i in indices], fixed, d, stats) for d, indices in CELLS.items()]
    for p in [plan(), *plans]:
        limit = int(GUARD * p.s * p.t)
        raw = [limit, -limit, limit - 1, 1 - limit, 0, -1, 1]
        # All six t_j at their positive endpoint require a sign beyond 96 bits.
        b = sum((q // 2) * (p.t // q) for q in fixed) - 3 * p.t
        assert abs(b * p.s) < limit
        raw.extend([b * p.s, -b * p.s])
        raw += [rng.randint(-limit, limit) for _ in range(55)]
        rows = centered(p, raw)
        draws = [4, 65532] + [4 + 8 * rng.randrange(8192) for _ in range(62)]
        for group in banks:
            for a in (1, 3):
                check(p, group, a, raw, rows, draws, stats)
    assert stats["different early words"] and stats["output words"] == 6 * 15 * 2 * 64 * 11
    assert stats["need extra sign bit"] >= 6 * 15 * 2
    print("Short packet checks", dict(stats))
    prices()


if __name__ == "__main__":
    if not __debug__ or ctx.threads != 1:
        raise RuntimeError("Use one thread with assertions")
    audit()
