"""Check a scaled export through its ordinary residues and reprice protected stops."""

from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_CEILING, localcontext
from random import Random

from gfn_checks import lengths
from gfn_discovery import MIXED, PLAIN
from gfn_discovery_direct_gain import HIGH, LOW
from gfn_discovery_direct_price import ARMS, TRAFFIC, price
from gfn_discovery_direct_short import ShortPlan
from gfn_discovery_scale_bridge import (
    COFACTORS, INPUT, MODULUS, ORDINARY, REPLAY, center, dot, nearest, rounded, shift,
)


OVERLAP = 949091813826599817550932631634971508465467393
WORD = 1 << 64
WEIGHTS = [nearest(WORD, p) for p in ORDINARY]
HALF_WORD = 1 << 32
LO = [center(w, HALF_WORD) for w in WEIGHTS]
HI = [nearest(w, HALF_WORD) for w in WEIGHTS]
ERROR = (sum(p//2 for p in ORDINARY)+1)//2
BASE = 1 << 31
COLUMNS = [[(m >> (31*j)) % BASE for m in [*COFACTORS, MODULUS]] for j in range(6)]
LOW_STEPS, HIGH_STEPS = 332_192_506, 332_756_650
SPAN = 1 << 20
DRAW, EXPORT = D("23.203218"), D("7.853344")
PREMIUM = D("1.05")


def exact_edge(coefficients, c, previous):
    """Compute sign of -sgn(c)*(x-previous) by six radix-2^31 columns."""
    sign = 1 if c < 0 else -1
    carry = -sign*previous
    for column in COLUMNS:
        total = carry+sign*dot(coefficients, column)
        assert abs(total) < 1 << 63
        carry = total >> 31
    assert carry in (-1, 0)
    return carry == 0


class Check:
    """Read-only reverse check of ordinary x, original words and two signed carries."""

    def __init__(self, plan):
        self.plan = plan
        self.limit = (plan.radix*WORD)//MODULUS
        weights = [*COFACTORS, MODULUS]
        self.ordinary = [[center(w, p) for w in weights] for p in REPLAY[6:]]
        self.compact = []
        for q, scale in zip(plan.primes, plan.scale, strict=True):
            entries = [*weights, plan.radix, -512*pow(scale, -1, q)]
            self.compact.append([center(w, q) for w in entries])

    def verify(self, image, plain, c, previous, counts, *, skip=None):
        if len(image) != 11 or len(plain) != 12 or max(abs(c), abs(previous)) > 512:
            return False
        for word, p in zip(plain, REPLAY, strict=True):
            if not 0 <= word < p:
                return False
        terms = [center(w*inv, p) for w, inv, p in zip(plain[:6], INPUT, ORDINARY, strict=True)]
        level = -rounded(terms)
        if abs(level) > 3:
            return False
        # A wrapping sum estimates the small signed x/P. The 30-bit projection
        # prevents the implied lift from being an integer period off.
        upper = (4*sum(terms)+sum(a for a, h in zip(terms, HI, strict=True) if h == 5)) % HALF_WORD
        z = center(dot(terms, LO)+(upper << 32), WORD)
        assert z == center(dot(terms, WEIGHTS), WORD)
        if not ERROR-self.limit < z < self.limit-ERROR:
            return False
        coeff = [*terms, level]
        if skip != "integrality" and (sum(a & 511 for a in coeff)-previous) & 511:
            return False
        for row, w, p in zip(self.ordinary, plain[6:], REPLAY[6:], strict=True):
            if dot(coeff, row) % p != w:
                return False
        for j, (row, w, q) in enumerate(zip(self.compact, image, self.plan.primes, strict=True)):
            if 16*abs(w) >= (17 if j < 5 else 16)*q:
                return False
            if (dot([*coeff, c, w], row)-previous) % q:
                return False
        if abs(c) == 512 and skip != "edge":
            if abs(z) <= ERROR+1:
                counts["fallback"] += 1
                return exact_edge(coeff, c, previous)
            counts["fast sign"] += 1
            return (z > 0) != (c > 0)
        return True


def bounds():
    mass = sum(p//2 for p in ORDINARY)
    coarse = sum(abs(p-(1 << 30)) for p in ORDINARY)+12
    assert 10*coarse < 8*(1 << 30)
    assert mass//2+(1 << 28)+6 < 1 << 31
    assert all(p % 512 == 1 and (p//2)*w < 1 << 63 for p, w in zip(ORDINARY, WEIGHTS, strict=True))
    assert set(HI) == {4, 5} and max(map(abs, LO)) < 1 << 31
    assert 512*WORD < MODULUS < 1 << 186
    assert (mass+4)*BASE < 1 << 63
    # Include a raw word, the signed carry, the lift and an incoming correction.
    q = max(ShortPlan(HIGH, 1, raw=True).primes)
    assert (mass+3+512+17*q//16)*(q//2)+512 < 1 << 63
    minimum = (512*LOW*WORD)//MODULUS
    maximum = (512*HIGH*WORD)//MODULUS
    assert 10*maximum < WORD
    assert minimum*8544 > (2*ERROR+3)*10**6
    print("High and signed low", HI, LO)
    print("Projection error, endpoint bounds, clearance factor",
          ERROR, minimum, maximum, round(minimum*.008544/(2*ERROR+3), 6))


def reference(plan, words, plain, c, incoming):
    """Independent lift from the last six ordinary fields and exact integer division."""
    x, m = 0, 1
    for w, q in zip(plain[6:], REPLAY[6:], strict=True):
        x += m*((w-x)*pow(m, -1, q) % q)
        m *= q
    assert m > 2*plan.radix
    if 2*x > m:
        x -= m
    e, remainder = divmod(x-incoming+plan.radix*c, 512)
    assert not remainder and abs(e) <= plan.radix and abs(x) < plan.radix
    assert all(x % q == w for w, q in zip(plain, REPLAY, strict=True))
    assert all((e*z-w) % q == 0 for w, z, q in zip(words, plan.scale, plan.primes, strict=True))
    return e


def exercise(s, rng, counts):
    plan = ShortPlan(s, 1, raw=True)
    check = Check(plan)
    b = plan.radix

    def encode(d, denominator=1):
        return [center(d*z*pow(denominator, -1, q), q)
                for z, q in zip(plan.scale, plan.primes, strict=True)]

    def witness(e):
        vals = [center(e*pow(s//q, -1, q), q) for q in plan.variable]
        total = sum(t*(s//q) for q, t in zip(plan.variable, vals, strict=True))
        level, rem = divmod(e-total, s)
        assert not rem
        return level+rounded(vals)

    for sign in (-1, 1):
        digits = [sign*d for d in (b, b-1, b-2, b-s//2, b-s, s, 1, 0, -1, -s)]
        digits.extend(rng.randrange(-b, b+1) for _ in range(512))
        digits.append(sign*b)
        carries = list(map(witness, digits))
        assert carries[-1] == sign*512
        for i, (e, c, prev) in enumerate(zip(digits, carries, shift(carries), strict=True)):
            words = encode(e)
            for j, q in enumerate(plan.variable):
                if abs(words[j]) <= q//16:
                    words[j] += q if words[j] > 0 or (words[j] == 0 and sign > 0) else -q
                    counts["widened"] += 1
            plain = [(512*e-b*c+prev) % p for p in REPLAY]
            assert check.verify(words, plain, c, prev, counts)
            assert reference(plan, words, plain, c, prev) == e
            counts["passed"] += 1
            if i:
                continue
            assert not check.verify(words, plain, c, -prev, counts)
            assert not check.verify(words, plain, 0, prev, counts)
            counts["rejected"] += 2
            for row, fields in ((words, plan.primes), (plain, REPLAY)):
                for j, q in enumerate(fields):
                    old = row[j]
                    row[j] = (old+1) % q
                    assert not check.verify(words, plain, c, prev, counts)
                    row[j] = old
                    counts["rejected"] += 1
            for row, fields in ((words, plan.primes), (plain, REPLAY)):
                old = row[0]
                row[0] += 3*fields[0]
                assert not check.verify(words, plain, c, prev, counts)
                row[0] = old
                counts["rejected"] += 1

        for delta in (1, s//2):
            words = encode(sign*(b+delta))
            plain = [sign*512*delta % p for p in REPLAY]
            assert check.verify(words, plain, sign*512, 0, counts, skip="edge")
            assert not check.verify(words, plain, sign*512, 0, counts)
            counts["rejected"] += 1
        words = encode(sign, 512)
        plain = [sign % p for p in REPLAY]
        assert check.verify(words, plain, 0, 0, counts, skip="integrality")
        assert not check.verify(words, plain, 0, 0, counts)
        counts["rejected"] += 1
        # Legal scaled e, coherent ordinary x exactly at the excluded radius.
        plain = [sign*b % p for p in REPLAY]
        assert not check.verify(encode(sign*s), plain, 0, 0, counts)
        counts["rejected"] += 1


def geometry():
    cut = 317*SPAN
    fixed = 18*SPAN-1
    assert price.PLAIN == fixed and price.carry.SPAN == SPAN
    assert 316*SPAN+PLAIN < LOW_STEPS < cut < cut+PLAIN+1 < HIGH_STEPS < 318*SPAN
    endpoints = (LOW_STEPS, cut-1, cut, cut+1, cut+PLAIN, cut+PLAIN+1, HIGH_STEPS)
    results = []
    for steps in endpoints:
        start = draws = exports = 0
        for length in lengths(steps, PLAIN):
            width = MIXED if start < steps-fixed else PLAIN
            count = (length-1)//width+1
            start += length
            draws += count
            exports += count+1
        assert start == steps
        print("Steps, draws, exports", steps, draws, exports)
        results.append((draws, exports))
    assert all(x <= results[-1][0] and y <= results[-1][1] for x, y in results)
    return results[-1]


def fees():
    terminal = D("18.919517")
    old = D("2206533.442829159813891905")
    boundary = (683*DRAW+684*EXPORT)/1000
    mixed = HIGH_STEPS-price.PLAIN
    checks, repeat = D("18316.878550"), D("58.055971")
    initial = 4625+old/100+checks+3*terminal+318*boundary
    retry = 4625+PREMIUM*(repeat+boundary)
    products = 4096+(mixed+11)//12
    confirmation = 8225+D("1.10")*(HIGH_STEPS*D(".006885231")+
                                   products*D(".012741798")+3*terminal)
    fixed = 7200+100*price.YEAR+41*(3045904+3*terminal)+164*confirmation+PREMIUM*12000*3*terminal
    with redirect_stdout(None):
        control = price.proof_cost(LOW, HIGH, terminal)
    assert abs(control[1]-initial) < D("1e-19")
    assert (control[0], *control[2:]) == (mixed, retry, fixed)
    print("Setup and retry overhead, confirmation seconds, fixed years",
          round(initial, 9), retry, confirmation, round(fixed/price.YEAR, 9))
    return mixed, initial, retry, fixed


def campaign():
    draws, exports = geometry()
    mixed, primary, retry, fixed = fees()
    year = D(price.YEAR)
    windows = int((D(2)**(price.DEPTH-44)).to_integral_value(rounding=ROUND_CEILING))
    screen = price.EARLY+(windows-(1 << 26))*price.FEE/year
    moment = price.fourth_ceiling(price.LIVE)
    _, m, p = price.V_RATES
    endpoint = (25*price.PLANES+8*price.LANES)*price.STEP/price.WORK
    gain = (price.REFERENCE["minimum"]-189218)*price.HALF_WEIGHT-12*price.BARRIER-TRAFFIC
    controls = (D("110522.648"), D("111611.204"))
    for (density, jobs, target, budget), expected in zip(ARMS, controls, strict=True):
        prob = price.PROBABILITY*density*(44+D(windows).ln()/D(2).ln())
        score, starts, _ = price.supply_score(jobs, prob, moment)
        assert score-D("6e-37") >= target > price.supply_score(jobs-1, prob, moment)[0]
        extra = PREMIUM*starts
        nm, np = jobs*mixed, jobs*price.PLAIN+extra*SPAN
        short = D(nm)/33+np/32
        inside = (nm+np-short)/(year*10**6)
        exits = short/(year*1000)
        base = screen+(jobs*primary+starts*retry+fixed+3*86400+(m*nm+p*np)/1000)/year
        trial = base+exits*endpoint/1000-inside*gain
        assert abs(trial-expected) < D(".001")
        starts_per_ms = (318*jobs+extra)/(1000*year)
        retry_per_ms = extra/(1000*year)
        d = (draws*jobs+683*extra)/(1000*year)
        e = (exports*jobs+684*extra)/(1000*year)
        assert d < 683*starts_per_ms and e < 684*starts_per_ms
        setup = (jobs+extra)/year
        print("Density, jobs, starts, score", density, jobs, starts, round(score, 13))
        print("Per ms export, draw, span, retry, per plan second",
              *(round(x, 9) for x in (e, d, starts_per_ms, retry_per_ms, setup)))
        print("Old provision, cap slack, additive 160.2131 ms every span or retry only",
              *(round(x, 6) for x in (starts_per_ms*(683*DRAW+684*EXPORT),
                  (683*starts_per_ms-d)*DRAW+(684*starts_per_ms-e)*EXPORT,
                  D("160.2131")*starts_per_ms, D("160.2131")*retry_per_ms)))
        # Round up the fractional short-slice count at every possible forced cut.
        added = (13959*jobs+683*extra)/(1000*year)
        for delay, exit_ms in ((D(0), D(0)), (D(".660279"), D(0)), (D(".660279"), D(".5"))):
            waits = 141*delay
            loss = added*(1+(gain-waits+endpoint)/1000)
            total = trial+setup+waits*inside+exit_ms*(exits+added)+loss
            margin = budget-total
            assert margin > 0
            import_cost = D("160.2131")*starts_per_ms
            common = (margin-import_cost)/(d+e)
            tie = total+import_cost+(d+e)*common
            assert abs(tie-budget) < D("1e-44")
            print("Wait us, additional exit ms, projected years before bridge, remaining years,"
                  " export-only delta ms, common delta ms, single combined cap ms",
                  delay, exit_ms, *(round(x, 7) for x in
                  (total, margin, (margin-import_cost)/e, common, DRAW+EXPORT+(margin-import_cost)/e)))
            for added_ms in (D(5), D(10)):
                sensitivity = total+import_cost+added_ms*(e+d)
                print("Common delta ms, sensitivity years, saved %, speedup", added_ms,
                      round(sensitivity, 6), round(100*(1-sensitivity/budget), 7),
                      round(budget/sensitivity, 8))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic and price controls")
    bounds()
    generator = Random(20261221496)
    stats = Counter()
    for sample in (LOW, HIGH, OVERLAP):
        exercise(sample, generator, stats)
    assert stats["widened"] and stats["fast sign"] and stats["fallback"]
    print(dict(stats))
    with localcontext() as context:
        context.prec = 60
        campaign()
