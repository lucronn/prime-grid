"""Upper bracket on the value of full sign information under the shift-four model."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext, ROUND_CEILING
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import prod
from sys import argv

from flint import arb, ctx

import gfn_wave_ceiling as widths
from gfn_discovery_survival import (
    SURVIVAL, archive_panel, extra, fifth, final, grants, late, shared, summed, survey,
)


MULTIPLIER = 27_000
MINIMUM = 1_540_000
MAX_WIDTH = 999_742
MASS = (".101087296434", ".008053088075", ".00932001100056")
TERMS = ((1_562_267, ".500088382620094158", "112524.691365", 819_028_622_393),
         (1_578_064, ".500088699687075415", "113642.000729", 822_343_813_503))
REVERSE = ((2_062_595, 801, "e51b7170b28ef2a3be35df65880ff93f8a8f62870b43b3c9093cdb31a7538629"),
           (2_043_992, 755, "62b322b315bb982362448bc84c0d64a1f8f0dc7539eb1cf913083d7ab26eaa9e"))
DRAW_HASHES = (
    ("b4ab0826a57b6541ca922c228e0bcfad91fad68574c45081b75539e6365d9496",
     "066f82a764e331ff03467da35653796fb91840fea469584fcfced3f67aa14167",
     "eea95e2b36694b744561fd7ad90342a35d5206bca3f5c2eb4d019cc1b7a04657"),
    ("094b219547f2eb003ea8bbb1844965037b442d19ffd5a861a6c148ef5026dda5",
     "5ca360654261b77583c22d8e04087b7aac7d71782177385274b29fa7e0cc7908",
     "6d191302fe3a6a24c94d707bbe9cf382bb1fc508fb3826e52670184e7cdd0188"),
)


def restore():
    sample = extra.sample
    bands = ((sample.START, sample.LENGTH, 202612210533, sample.OBSERVED),
             (extra.START, extra.LENGTH, extra.SEED, extra.OBSERVED))
    for i, (start, length, seed, observed) in enumerate(bands):
        with redirect_stdout(None):
            stats, digests, signed = sample.sign_sample(start, length, seed)
        assert digests == DRAW_HASHES[i] and stats == observed
        total = int(signed[signed > 0].sum())
        assert total-int(signed.sum()) == observed[1]
        assert (total, int(signed.max()), sha256(signed).hexdigest()) == REVERSE[i]
        print("Band, positive mass numerator, peak, signed SHA256", i, total,
              int(signed.max()), sha256(signed).hexdigest())


def charge_counts():
    """Supporting lines to log products for six independent count experiments."""
    first, second, third = fifth.streams()
    first = first+((survey.TRIALS, survey.HITS, survey.law()[-1]),)
    groups = first, second, third
    assert sum(len(group) for group in groups) == 6
    cost = arb(0)
    for rows, t in zip(groups, map(arb, (".100", ".008", ".0093")), strict=True):
        exposure = sum(F(n)/scale for n, _, scale in rows)
        a = arb(exposure.numerator)/exposure.denominator
        slope = arb(0)
        for n, z, scale in rows:
            f = arb(scale.numerator)/scale.denominator
            beta = MULTIPLIER/(a+MULTIPLIER*t/f)
            assert 0 < beta < 1 and 0 < t < f
            derivative = n*beta/(f-beta*t)
            slope += derivative
            cost += -z*(1-beta).log()+n*(1-beta*t/f).log()+t*derivative
        assert (slope-MULTIPLIER).contains(0)
    old = fifth.joint.campaign.paired
    trimmed = arb(4*(old.START % old.WHEEL))/old.START
    return cost+MULTIPLIER*trimmed


def charge_signs():
    """Reverse all compatible signs, preserving the pair products."""
    gram = summed.GRAM
    m, _, observed, _ = gram.OBSERVED[83]
    n = gram.ROWS

    def phi(stake):
        return -4*((1-stake/2).log()+stake/2)

    stake = arb(".12")
    scale = stake/(2*n)
    assert observed == 6_957_103 and 0 < m*stake/n < arb("1.95")
    cost = observed*scale/(1-1089*scale)+m*phi(stake)*summed.pair_bound()
    gains = [m*stake]
    for j, data in enumerate((extra.sample.OBSERVED, extra.OBSERVED)):
        m = data[0]
        n = extra.sample.ROWS
        stake = arb((".025", ".030")[j])
        moment = arb((".000806885489500", ".000813730032250")[j])
        with redirect_stdout(None):
            late.certify(j)
        assert 0 < m*stake/n < arb("1.95") and 0 < stake < 2
        gains.append(2*n*(1-(-m*stake/(2*n)).exp()))
        cost += stake*REVERSE[j][0]/(2*n)+m*phi(stake)*moment
    return cost, gains


def certificate():
    h = tuple(map(arb, MASS))
    half = sum(h)/2
    coefficient = arb(str(SURVIVAL))*(half.exp()-1)/half/(1-arb(MAX_WIDTH)/widths.HEIGHT)
    c = arb(".611")
    assert coefficient < c
    counts = charge_counts()
    signs, gains = charge_signs()
    population = (3_600_000, 5_760_000, 5_760_000)
    gaps = [g-2*MULTIPLIER*c*upper*size/MINIMUM
            for g, upper, size in zip(gains, h, population, strict=True)]
    assert all(gap > 0 for gap in gaps)
    total = (counts+signs+arb(10**9).log())/MULTIPLIER
    digits = (total*10**14).ceil().unique_fmpz()
    assert digits is not None
    print("Multiplier, charges, sign slope margins, joint upper", MULTIPLIER,
          *(v.str(15) for v in (counts, signs, *gaps, total)))
    return arb(int(digits))/10**14


def profile():
    left = widths.axis(237380, 247387, 1619, 241231, widths.X_HASH)
    right = widths.axis(219470, 228725, 2017, 221870, widths.Y_HASH)
    assert left[0]*right[0] == widths.LOW
    rows = widths.profile(lambda z: widths.counts(left, right, z), 64, widths.anchors())
    lower = final.MASS_FLOOR+D(".00760143881745")+D(".00878699945115")
    removed = 1-(-lower/2).exp()
    assert 2*3_600_000*final.MAX_A < 24_045
    assert late.GRID*D(".00208715416429") < 24_045

    def covered(m):
        early = widths.early(m)
        return min(SURVIVAL*m, early-removed*max(0, early-24_045))

    uniform = widths.budget(rows, lambda m: m*SURVIVAL, exact=False)
    joint = widths.budget(rows, covered, exact=False)
    assert joint.widths[0] == MAX_WIDTH and joint.sizes[-1] > max(t[0] for t in TERMS)
    assert all(a <= b for a, b in zip(joint.sizes, uniform.sizes, strict=True))
    print("Nonempty width cells, upper means at full list", len(rows),
          uniform.sizes[-1], joint.sizes[-1])
    return uniform, joint


def crossing(index, table, total, delivered):
    cap, target, _, _ = TERMS[index]
    rho = arb(1) if index == 0 else arb(".99")
    p = arb("1.781072417990198")*79*rho/widths.HEIGHT
    magnitude = p*(sum(map(arb, MASS))+arb("1e-12")).exp()/(1-arb(MAX_WIDTH)/widths.HEIGHT)
    slope = p*(total/2+arb("1e-12")).exp()/(1-magnitude)
    weight, debit = arb(1), arb(0)
    if delivered:
        weight -= arb(".000012852088016069")
        assert D(".000012852088016069") < widths.pressure_floor()
        debit = arb(".0030042202")
        assert final.RECOVERY.RESIDUAL == D(".0030042202")
    else:
        target = ".5"
    epsilon = arb(256)/((1 << 55)-1)

    def upper(k):
        bits = arb(str(table.at(k)[0]))
        hazard = slope*(k+bits/(widths.HEIGHT-MAX_WIDTH))
        return weight*(1-(-hazard).exp()+epsilon)-debit

    lo, hi = MINIMUM, cap
    assert upper(lo) < arb(target) < upper(hi)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if upper(mid) < arb(target):
            lo = mid
        else:
            hi = mid
    assert upper(lo) < arb(target) < upper(hi)
    print("Density, delivered, first open, adjacent upper scores",
          rho.str(3), delivered, hi, upper(lo).str(18), upper(hi).str(18))
    return lo


def model_fee(index, panel, n, bits):
    bill, groups, _, screen, _, _ = panel
    (retries, slow), _ = final.checkpoints(n)
    blocks = final.wave.upper_blocks(n, groups)
    plan = shared.Campaign(extra.OLD[index].density, n, n, retries, D(TERMS[index][1]),
                           bits, 3*n, blocks, bill)
    serial = fifth.price(plan, slow, screen, 7)
    surcharge = n*grants.JOB+retries*grants.RETRY+grants.TERMINAL
    after = grants.extra(n-grants.EARLIEST, retries-grants.UNSPLIT)
    assert after < 0 and retries-grants.UNSPLIT > grants.EXCLUDED
    return serial+(surcharge+after)/grants.YEAR


def prices():
    total = certificate()
    tables = profile()
    with redirect_stdout(None):
        panel = archive_panel()
    assert shared.P < shared.carry.MIXED and grants.DROP < grants.FLOOR
    for i, (cap, _, published, credit) in enumerate(TERMS):
        old = model_fee(i, panel, cap, credit)
        assert round(old, 6) == D(published)
        previous = D(0)
        for table in tables:
            crossing(i, table, total, False)
            n = crossing(i, table, total, True)
            bits = int(table.at(n)[0].to_integral_value(rounding=ROUND_CEILING))
            floor = model_fee(i, panel, n, bits)
            assert previous < floor < old
            previous = floor
            print("Last failing n, width, original, price floor, max saved, %, speedup", n, bits,
                  *(round(v, 12) for v in (old, floor, old-floor, 100*(1-floor/old), old/floor)))
            print("Rules out .25 and .2 percent", floor > old*D(".9975"), floor > old*D(".998"))


def controls():
    """Use exact count laws including degenerate supports, and shared sign columns."""
    events = paths = 0
    for p, stake in product((F(0), F(1, 3), F(5, 8), F(1)), (F(1, 5), F(3, 4))):
        expected = F()
        for bits in product((0, 1), repeat=3):
            probability = prod(p if b else 1-p for b in bits)
            if not probability:
                continue
            m = sum(bits)
            bet = (1-stake)**m/(1-p*stake)**3
            # The second row is the opposite of the first in every column.
            # This conditional mark distribution also varies with the count.
            q = F(m+1, 6)
            a = abs(q-F(1, 2))/2
            for signs in product((-1, 1), repeat=m):
                weight = prod(q if s == 1 else 1-q for s in signs)
                orientation = 1 if 2*q > 1 else -1
                column = prod(1-orientation*s*stake/4 for s in signs)/(1-stake*a)**m
                d = F(abs(sum(signs)), 4*m) if m else F()
                row = sum((1-stake*v)/(1-stake*d) for v in (F(), 2*d))/2
                expected += probability*weight*bet*column*row
                paths += 1
        assert expected == 1
        events += 1

    # Two equiprobable realizations. Each position has inclusion at most 1/2.
    # At a given expected size every maximizer can take each top weight once.
    seen = {}
    widths4 = (13, 8, 5, 1)
    cases = 0
    for allocation in product((0, 1, 2), repeat=4):
        selected = [w for w, state in zip(widths4, allocation, strict=True) if state]
        occupied = len(selected)
        seen[occupied] = max(seen.get(occupied, 0), sum(selected))
        for cap in range(max(allocation.count(1), allocation.count(2)), 6):
            guaranteed = min(sum(w for w, state in zip(widths4, allocation, strict=True)
                                 if state == bit)+20*(cap-allocation.count(bit)) for bit in (1, 2))
            for n in range(occupied+1):
                assert 2*guaranteed <= sum(widths4[:n])+20*(2*cap-n)
                cases += 1
    assert all(seen[j] == sum(widths4[:j]) for j in range(5))
    # On either mask keep the compatible row, not a random member of all four.
    compatible = (0, 1, 0, 1)
    assert min(max(compatible[:2]), max(compatible[2:])) > sum(compatible)/4
    print("Bet laws, paths, price inequalities, sharp width vertices", events, paths, cases, len(seen))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable evidence, count and price checks")
    with ctx.workprec(224), localcontext() as decimal:
        decimal.prec = 60
        if argv[1:] == ["--signs"]:
            restore()
        elif not argv[1:]:
            controls()
            prices()
        else:
            raise SystemExit("use --signs for the two archived sign reconstructions")
