"""Verify scale changes between the five-factor square and ordinary replay fields."""

from collections import Counter
from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction as Q
from math import prod
from random import Random

from gfn_aligned_octet_axes import POOL, grid
from gfn_aligned_octet_boundary import Boundary, REPLAY, R
from gfn_aligned_octet_moment import fourth_ceiling, supply_score
from gfn_aligned_octet_price import V_RATES
from gfn_aligned_octet_quota import (
    DEPTH, EARLY, FEE, LIVE, PLAIN, PROBABILITY, YEAR, carry, proof_cost,
)
from gfn_discovery_direct_gain import HIGH, LOW, Plan
from gfn_dither import center, dot, nearest, shift, square, value

SCALE = 1 << 30
EXTRA = 1 << 24
ORDINARY = REPLAY[:6]
MODULUS = prod(ORDINARY)
COFACTORS = [MODULUS//p for p in ORDINARY]
INPUT = [pow(m, -1, p) for m, p in zip(COFACTORS, ORDINARY, strict=True)]


def inverse_shift(digits):
    return [*digits[1:], -digits[0]]


def rounded(terms):
    """A single signed word suffices for the approximate carry."""
    partial = 1 << 28
    for t in terms:
        partial += t >> 1
        assert -(1 << 31) <= partial < 1 << 31
    return partial >> 29


def inventory():
    left, right = grid(1, 3350, 5300, 117*10**25)
    axes = [[tuple(POOL[i] for i in row[1]) for row in axis] for axis in (left, right)]
    used = {q for axis in axes for row in axis for q in row}
    assert len(used) == 115 and all(q % 512 == 1 for q in used.union(REPLAY))
    assert {nearest(2*SCALE, q) for q in used} == {2, 3}
    for bits, fixed in ((31, False), (30, False), (30, True), (29, True)):
        scale = 1 << bits
        weights = {q: 1 if fixed else nearest(scale, q) for q in used}
        errors = {q: abs(weights[q]*q-scale)+30*weights[q] for q in used}
        upper = [max(sum(errors[q] for q in row) for row in axis) for axis in axes]
        assert (sum(upper) < scale) == (bits != 29)
        print("Projection bits, constant weight, axis error sum", bits, fixed, sum(upper)/(2*scale))
    # For the implemented half shifts the rounding cost is at most 1/scale per term.
    limits = [max(sum(abs(q-SCALE) for q in row) for row in axis) for axis in axes]
    error = Q(sum(limits)+10, 2*SCALE)
    backward = Q(sum(abs(p-SCALE) for p in ORDINARY)+12, 2*SCALE)
    assert error < Q(".491456") and backward + Q(512*HIGH+EXTRA, MODULUS) < Q(1, 2)
    assert 5*(max(used)//4+1)+(1 << 28) < 1 << 31
    assert 6*(max(ORDINARY)//4+1)+(1 << 28) < 1 << 31
    assert (Q(1, 2)-error)*512*LOW > 512
    assert (5*(max(used)//2)+3)*(max(REPLAY)//2)+512 < 1 << 63
    assert (6*(max(ORDINARY)//2)+3+2*256)*(POOL[0]//2) < 1 << 63
    print("Constant half-shift errors, ordinary size fraction", float(error), float(backward),
          float(Q(512*HIGH+EXTRA, MODULUS)))
    samples = [prod(axes[0][i]+axes[1][j]) for i, j in ((1428, 1890), (2660, 1809), (454, 310))]
    assert samples[:2] == [LOW, HIGH]
    assert sum(samples[2] % p == 0 for p in REPLAY) == 4
    return samples


class Verifier:
    """Recover signed coordinates independently by successive modular lifts."""

    def __init__(self, fields, scaled, limit):
        self.fields = fields
        self.limit = limit
        self.scale = R**2 if scaled else 1
        self.steps = []
        prefix = 1
        for q in fields[:6]:
            self.steps.append((q, prefix, pow(prefix, -1, q)))
            prefix *= q
        assert prefix > 2*limit
        self.product = prefix

    def digit(self, words):
        x = 0
        for w, (q, prefix, inv) in zip(words[:6], self.steps, strict=True):
            x += prefix*((w*self.scale-x)*inv % q)
        if 2*x > self.product:
            x -= self.product
        if abs(x) > self.limit:
            raise ValueError("digit outside the allowed interval")
        for w, q in zip(words, self.fields, strict=True):
            lower = 1-q if self.scale != 1 else 0
            if not lower <= w < q or (w*self.scale-x) % q:
                raise ValueError("inconsistent residue")
        return x


class Adapter:
    def __init__(self, plan):
        self.boundary = Boundary(plan.variable)
        self.base, self.s = plan.radix, plan.s
        self.compact = Verifier(plan.primes, True, self.base)
        self.ordinary = Verifier(REPLAY, False, self.base+EXTRA)
        self.export_rows = [[center(512*m, p) for m in row] for p, row in
                            zip(REPLAY, self.boundary.reduction, strict=True)]
        # Seven CRT terms, minus the low digit, and the signed adjacent correction.
        self.import_rows = []
        for q in plan.primes:
            scale = pow(512*R**2, -1, q)
            terms = [*COFACTORS, MODULUS, -1, self.base]
            self.import_rows.append([center(t*scale, q) for t in terms])

    def export(self, compact):
        lifted = [self.boundary.lift(row) for row in compact]
        slope = [rounded(row[:5]) for row in lifted]
        carries = [b+row[-1] for b, row in zip(slope, lifted, strict=True)]
        assert max(map(abs, slope)) <= 3 and max(map(abs, carries)) <= 512
        out = []
        for row, b, inc in zip(lifted, slope, shift(carries), strict=True):
            terms = [*row[:5], -b]
            out.append([(dot(terms, w)+inc) % p for w, p in zip(self.export_rows, REPLAY, strict=True)])
        return out

    def restore(self, ordinary):
        lifted, low = [], []
        for row in ordinary:
            terms = [center(w*a, p) for w, a, p in zip(row[:6], INPUT, ORDINARY, strict=True)]
            level = -rounded(terms)
            assert abs(level) <= 3
            residue = center(sum(t & 511 for t in terms)+level, 512)
            lifted.append([*terms, level, residue])
            low.append(residue)
        return [[center(dot([*row, next_low], w), q) for w, q in
                 zip(self.import_rows, self.compact.fields, strict=True)]
                for row, next_low in zip(lifted, inverse_shift(low), strict=True)]

    def check(self, compact, ordinary, exporting, *, length):
        if length <= 0 or len(compact) != length or len(ordinary) != length:
            raise ValueError("incorrect ring length")
        encoded = [self.compact.digit(row) for row in compact]
        plain = [self.ordinary.digit(row) for row in ordinary]
        if exporting:
            if max(map(abs, plain)) >= self.base:
                raise ValueError("export overflow")
            residual = [512*d-x for d, x in zip(encoded, plain, strict=True)]
            carry_words = [nearest(r, self.base) for r in residual]
            if max(map(abs, carry_words)) > 512:
                raise ValueError("export correction")
            expected = [self.base*c-u for c, u in zip(carry_words, shift(carry_words), strict=True)]
            if residual != expected:
                raise ValueError("export relation")
        else:
            low = [(x+256) % 512-256 for x in plain]
            for i, x in enumerate(plain):
                following = low[i+1] if i+1 < len(low) else -low[0]
                if encoded[i] != (x-low[i])//512+self.s*following:
                    raise ValueError("import relation")
        assert value(plain, self.base) == (512*value(encoded, self.base)) % (self.base**len(plain)+1)
        return encoded, plain


def damage(adapter, compact, plain, exporting, counts):
    def reject(first, second):
        try:
            adapter.check(first, second, exporting, length=16)
        except ValueError:
            counts["rejected"] += 1
            return
        raise AssertionError("accepted damaged transfer")

    reject([], [])
    reject([[0]*11]*16, [[0]*12]*15)
    reject([[0]*11]*15, [[0]*12]*15)
    for image, fields in ((compact, adapter.compact.fields), (plain, REPLAY)):
        for j, q in enumerate(fields):
            before = image[0][j]
            image[0][j] = (before+1) % q
            reject(compact, plain)
            image[0][j] = before
    # A consistent replacement can pass every per-coordinate congruence.
    if exporting:
        reject(compact, plain[1:]+plain[:1])
        e = [adapter.compact.digit(row) for row in compact]
        x = [adapter.ordinary.digit(row) for row in plain]
        last = nearest(512*e[-1]-x[-1], adapter.base)
        assert last
        reject(compact, [[(x[0]+2*last) % p for p in REPLAY], *plain[1:]])
    else:
        reject(compact[1:]+compact[:1], plain)
        x = [adapter.ordinary.digit(row) for row in plain]
        low = [center(v, 512) for v in x]
        wrong = [adapter.boundary.encode((v-u)//512+adapter.s*adjacent, 0)
                 for v, u, adjacent in zip(x, low, shift(low), strict=True)]
        reject(wrong, plain)


def trials(s, rng, counts, *, raw=False):
    plans = {a: Plan(s, a, raw=raw) for a in (1, 3)}
    adapter = Adapter(plans[1])
    b = adapter.base
    boundary = adapter.boundary
    extremes = [sign*(b+EXTRA-j) for sign in (1, -1) for j in range(512)]
    ordinary = [[x % p for p in REPLAY] for x in extremes]
    compact = adapter.restore(ordinary)
    assert adapter.check(compact, ordinary, False, length=1024)[1] == extremes
    assert len({x % 512 for x in extremes}) == 512
    counts["extreme imports"] += len(extremes)
    starts = [[b, *([0]*15)], [-b, 0, 1, -1, *([b//2, -b//2]*6)],
              [rng.randint(-b, b) for _ in range(16)], [-3*s if j == 15 else 0 for j in range(16)]]
    for index, digits in enumerate(starts):
        expected = 512*value(digits, b) % (b**16+1)
        compact = [boundary.encode(d, rng.getrandbits(11)) for d in digits]
        for step in range(7):
            plain = adapter.export(compact)
            old, normal = adapter.check(compact, plain, True, length=16)
            assert value(normal, b) == expected
            if index == 2 and step == 0:
                damage(adapter, compact, plain, True, counts)
            compact = adapter.restore(plain)
            restored, _ = adapter.check(compact, plain, False, length=16)
            if index == 2 and step == 0:
                damage(adapter, compact, plain, False, counts)
            if index == step == 0:
                assert restored == [0, 1, *([0]*14)] and old != restored
            counts["distinct digit images"] += old != restored
            counts["round trips"] += 1
            if step == 6:
                break
            draws = [8*rng.randrange(8192)+4 for _ in compact]
            carries = [boundary.outgoing(boundary.lift(w), u, counts)
                       for w, u in zip(compact, draws, strict=True)]
            fresh = [boundary.refresh(w, h, inc) for w, h, inc in
                     zip(compact, carries, shift(carries), strict=True)]
            inputs = [adapter.compact.digit(w) for w in fresh]
            assert value(inputs, b) == value(restored, b)
            a = (1, 3)[step % 2]
            draws = [8*rng.randrange(8192)+4 for _ in inputs]
            digits = plans[a].step(square(inputs), draws, rng, counts)
            expected = a*expected**2 % (b**16+1)
            compact = [boundary.encode(x, rng.getrandbits(11)) for x in digits]
            counts["restarted squares"] += 1


def campaign():
    windows = int((D(2)**(DEPTH-44)).to_integral_value(rounding=ROUND_CEILING))
    bits = 44+D(windows).ln()/D(2).ln()
    late = (windows-(1 << 26))*FEE/YEAR
    moment = fourth_ceiling(LIVE)
    mixed, primary, retry, fixed = proof_cost(LOW, HIGH, D("18.919517"))
    _, m, p = V_RATES
    # Match the two current shift-four scores to the last published decimal.
    arms = ((D(1), 1_600_003, D(".50008836246"), D("112524.879600")),
            (D(".99"), 1_616_166, D(".50008867697"), D("113642.206628")))
    for density, jobs, target, benchmark in arms:
        probability = PROBABILITY*density*bits
        while supply_score(jobs, probability, moment)[0] < target:
            jobs += 1
        score, starts, shortage = supply_score(jobs, probability, moment)
        prior = supply_score(jobs-1, probability, moment)[0]
        assert prior < target <= score-D("6e-37")
        print("Density, jobs, retries, shortage, adjacent scores", density, jobs, starts,
              round(shortage, 9), round(prior, 13), round(score, 13))
        other = (fixed+jobs*primary+starts*retry+3*86400)/YEAR+EARLY
        extra = D("1.05")*starts
        phase = (jobs*(m*mixed+p*PLAIN)+extra*carry.SPAN*max(m, p))/(1000*YEAR)
        exposure = (318*jobs+extra)/(1000*YEAR)
        export, redraw = 684*exposure, 683*exposure
        print("Phase, years per export or redraw ms", round(phase, 6),
              round(export, 6), round(redraw, 6))
        favorable = D(28)/D("1099.0625")
        screen_limit = (benchmark-other-phase*(1-favorable))/late
        # One ordinary exit per slice of 33 mixed or 32 plain updates.
        internal = (jobs*(m*mixed*32/33+p*PLAIN*31/32)+extra*carry.SPAN*p*31/32)/(1000*YEAR)
        assert p*(1-favorable*31/32) > m*(1-favorable*32/33)
        internal_limit = (benchmark-other-phase+internal*favorable)/late
        print("Maximum late factors (all, internal), internal-only equal ms at .62",
              round(screen_limit, 8), round(internal_limit, 8),
              round((internal_limit-D(".62"))*late/(export+redraw), 6))
        for screen in (D(".62"), D(1)):
            gross = other+screen*late+phase
            need = (gross-benchmark)/phase
            assert 0 < need < 1
            print("Late factor, total, necessary phase cut %", screen, round(gross, 6),
                  round(100*need, 7))
            for delta, price in ((13, D("963.5625")), (28, D("1099.0625"))):
                cut = delta/price
                total = gross-phase*cut
                margin = benchmark-total
                print("Wide saving, price, saved %, speedup, equal ms limit",
                      delta, round(total, 6), round(100*margin/benchmark, 7),
                      round(benchmark/total, 8), round(margin/(export+redraw), 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable interval and arithmetic checks")
    stats = Counter()
    generator = Random(20261221358)
    for sample in inventory():
        trials(sample, generator, stats)
    assert stats["rejected"] == 168 and stats["restarted squares"] == 72
    print(dict(stats))
    with localcontext() as context:
        context.prec = 60
        campaign()
