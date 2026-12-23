"""Sum the pre-existing GFN likelihood witnesses and reprice both screening depths."""

from contextlib import redirect_stdout
from dataclasses import dataclass, replace
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from sys import argv

from flint import arb, ctx, fmpz
import gmpy2 as mp
import numpy as np

import gfn_wave_fifth as fifth
from gfn_wave_fifth import extra, final, joint, shared


GRAM = joint.campaign.gram
M = GRAM.OBSERVED[83][0]
N = GRAM.ROWS
THRESHOLD = 10**9
ROW = (7_064_441, 2_387_618_613, 1_026_070_991_249, 1_077)
PAIR = (3_527_955, 1_190_047_453, 510_966_138_771, 1_061)


def positive_moments(values, digest):
    signed = np.asarray(values, dtype="<i4")
    assert sha256(signed).hexdigest() == digest
    positive = signed[signed > 0].astype(np.int64)
    assert int(max(positive))**3*len(positive) < 2**63
    return tuple(int((positive**j).sum()) for j in (1, 2, 3))+(int(max(positive)),)


def reproduce():
    """Rebuild only the archived full 79–83 band with big-endian Legendre masks."""
    rng = np.random.default_rng(20261225013)
    ranks = rng.integers(0, GRAM.POPULATION, N, dtype="<u4")
    assert sha256(ranks).hexdigest() == "d2d59b401d9bcbfd68e04348472730bdc653a25ad0b3e340f7cac8724172ffd7"
    with redirect_stdout(None):
        rows = GRAM.census()[:GRAM.POPULATION][ranks]
        ks = GRAM.positions(False, GRAM.wheel())
    assert sha256(rows).hexdigest() == "be82c9d5290e6010a74d5ae6b0c8f54a1e7ae55997d0a4b55049f6a7117c71e9"
    assert sha256(ks).hexdigest() == "b84daf69f2f43d52628d015a81a35e13e2248a0916552226668c8ae581741194"
    assert len(set(ks)) == len(ks) == M
    _, multiplicities = np.unique(ranks, return_counts=True)
    assert (len(multiplicities), max(multiplicities)) == (64924, 3)

    def pack(bits):
        return mp.mpz(int.from_bytes(np.packbits(bits), "big") >> (-M % 8))

    def legendre(p):
        table = np.array([pow(a, (p-1)//2, p) == p-1 for a in range(p)], dtype=np.uint8)
        residues = ((ks % p)*pow(2, 24, p)+1) % p
        assert residues.all()
        return pack(table[residues])

    parity = pack(ks & 1)
    masks = {2: mp.mpz(0)}
    previous = mp.mpz(0)
    row_sums, pair_sums = [], []
    for i, value in enumerate(rows.tolist()):
        mismatch = parity
        for prime, exponent in fmpz(value).factor():
            if exponent % 2:
                p = int(prime)
                if p not in masks:
                    masks[p] = legendre(p)
                mismatch ^= masks[p]
        j = M-1-i
        hit = mp.jacobi(value, (int(ks[j]) << 24)+1) == 1-2*(int(ks[j]) & 1)
        assert bool(mp.bit_test(mismatch, M-1-j)) != hit
        row_sums.append(2*mp.popcount(mismatch)-M)
        if i % 2:
            pair_sums.append(M-2*mp.hamdist(previous, mismatch))
        previous = mismatch
    assert positive_moments(row_sums, "e227939f243803d965b92b9b439a47bd263ec3da46443912c14ab60726ad8290") == ROW
    assert positive_moments(pair_sums, "82b23f8d9c6ad9e61aed908b4ae696435951b6b555d0a8e9c760cbd6b5210069") == PAIR
    assert (M, ROW[0], ROW[0]-sum(row_sums), sum(x*x for x in pair_sums)) == GRAM.OBSERVED[83]
    assert min(row_sums) == -1089 and sum(x*x for x in row_sums) == 4_722_334_280
    print("Rank count, multiplicity, signed vector lengths", len(multiplicities), max(multiplicities),
          len(row_sums), len(pair_sums))
    print("Positive moments and maximum", ROW, PAIR)


def log_charge(stats, a):
    first, second, third, maximum = stats
    assert 0 < a*maximum < 1
    return a*first+a*a*second/2+a**3*third/(3*(1-a*maximum))


def controls():
    """Check the two-time sum, a selection failure and the observed numerator bounds."""
    paths = []
    for first in (F(1, 4), F(1, 2), F(3, 4)):
        for y, z in product(range(2), repeat=2):
            p = first if y else 1-first
            q = F(1+y, 3) if z else F(2-y, 3)
            initial = continued = F()
            for alt in (F(1, 8), F(3, 8), F(5, 8), F(7, 8)):
                weight = (alt if y else 1-alt)/p
                initial += weight
                continued += weight*(alt if z else 1-alt)/q
            paths.append((p*q/3, initial, continued))
    assert sum(p*u for p, u, _ in paths) == sum(p*v for p, _, v in paths) == 4
    thresholds = {max(u, v) for _, u, v in paths}
    for t in thresholds:
        assert t*sum(p for p, u, v in paths if max(u, v) >= t) <= 4
    winners = [(F(7, 4), F(1, 4)), (F(1, 4), F(7, 4))]
    assert all(sum(pair[j] for pair in winners)/2 == 1 for j in (0, 1))
    assert F(7, 4)*sum(max(pair) >= F(7, 4) for pair in winners)/2 > 1
    tests = 0
    for xs in product(range(1, 5), repeat=3):
        stats = tuple(sum(x**j for x in xs) for j in (1, 2, 3))+(max(xs),)
        for scale in range(1, 10):
            a = arb(scale)/40
            charge = -sum((1-a*x).log() for x in xs)
            cubic = sum(a*x+(a*x)**2/2+(a*x)**3/3 for x in xs)
            assert cubic < charge < log_charge(stats, a)
            tests += 1
    assert (7*2*6*100+2*99)*joint.RISK < joint.DEBIT
    print("Sum paths, thresholds, log checks", len(paths), len(thresholds), tests)


def pair_bound():
    def evidence(v):
        total = arb(0)
        for tick in range(1, 100):
            eta = arb(tick)/100
            total += (-log_charge(PAIR, eta/M)-(N//2)*(1-4*eta*v).log()).exp()
        return total

    floor = arb(".000521868243457862")
    upper = arb(".000521868243457863")
    assert evidence(floor) < THRESHOLD < evidence(upper)
    return upper


def sign_tangent(a, v):
    value = gradient = arb(0)
    for tick in range(1, 101):
        stake = arb(tick)/100
        assert M*stake/N < arb("1.95")
        phi = -4*((1-stake/2).log()+stake/2)
        charge = log_charge(ROW, stake/(2*N))+M*phi*v
        weight = (M*stake*a-charge).exp()
        value += weight
        gradient += M*stake*weight
    return value.log(), gradient/value


def count_tangent(points):
    """Use the same supporting point for each of the 42 count choices."""
    end = 83+(arb(5)/4).log()/arb(2).log()
    last = 83+(arb(13)/8).log()/arb(2).log()
    targets = (2*(arb(83)/79).log(), 2*(end/83).log(), 2*(last/end).log())
    streams = fifth.streams()[:len(points)]
    weights = arb(0)
    slopes = [arb(0) for _ in points]
    for digits in (None, 3, 4, 5, 6, 7):
        terms = []
        for rows, point, target in zip(streams, points, targets[:len(points)], strict=True):
            h = target if digits is None else (target*10**digits).floor()/10**digits
            region = []
            for n, z, scale in rows:
                f = arb(scale.numerator)/scale.denominator
                assert 0 < h < f and 0 < point < f
                ratio = z*(h/point).log()+(n-z)*((f-h)/(f-point)).log()
                g = z/point-(n-z)/(f-point)
                assert g > 0
                region.append((ratio, g))
            terms.append(region)
        for mask in range(1, 8):
            selected = [term for i, term in enumerate(terms[0]) if mask & (1 << i)]
            later = [group[0] for group in terms[1:]]
            weight = sum(r for r, _ in selected+later).exp()
            weights += weight
            slopes[0] += weight*sum(g for _, g in selected)
            for i, (_, g) in enumerate(later, 1):
                slopes[i] += weight*g
    return weights.log(), [g/weights for g in slopes]


@dataclass(frozen=True)
class Point:
    jobs: int
    offset: str
    a: str
    multiplier: str
    masses: tuple[str, ...]


# Pilot points are just certificates. All gradient and intercept checks run again.
POINTS = (
    Point(1_569_759, "0", ".00076492605369978723", "21337.563010088",
          (".09693875564581057074", ".00779912264489612398")),
    Point(1_585_628, "0", ".00076289579235137457", "21351.502098633",
          (".09693786269766407582", ".00779910559767027443")),
    Point(1_562_807, "-.5", ".00076357367038138617", "21109.195790303",
          (".09695340437427036349", ".00779940194303965122", ".00901508505994850524")),
    Point(1_578_605, "-.5", ".00076153708840692294", "21122.760998105",
          (".09695252719754361446", ".00779938535198534236", ".00901506198188743107")),
)


def coefficients(point, v):
    a = arb(point.a)
    multiplier = arb(point.multiplier)
    masses = list(map(arb, point.masses))
    sign, derivative = sign_tangent(a, v)
    count, slopes = count_tangent(masses)
    assert all(0 < multiplier-g < arb("1e-7") for g in slopes)
    assert abs(count+sign-arb(THRESHOLD).log()) < arb("1e-12")
    constant = count+sign-derivative*a-arb(THRESHOLD).log()
    constant += sum(g*t for g, t in zip(slopes, masses, strict=True))

    def rounded(x):
        integer = (10**12*x/multiplier).floor().unique_fmpz()
        assert integer is not None
        return D(int(integer))/10**12

    return rounded(constant), rounded(derivative)


@dataclass(frozen=True)
class Combined:
    old: fifth.Continuation
    new: fifth.Continuation

    @property
    def sample_risk(self):
        return self.old.sample_risk+fifth.REVIEW

    @property
    def mass_floor(self):
        return max(self.old.mass_floor, self.new.mass_floor)

    def exposure(self, k):
        return max(self.old.exposure(k), self.new.exposure(k))


def study(*refinements, gates=(10, 10)):
    controls()
    v = pair_bound()
    offers = [coefficients(point, v) for point in POINTS]
    print("Upper pair moment", v.str(18), "intercepts and slopes", offers)
    with redirect_stdout(None):
        band, upper = extra.certificate()
        matched, adverse, batches = extra.tariff()
        counts, widths, rates, revised = extra.panel(upper)
        bill = replace(shared.tariff(4, shared.carry.prices()), screen=shared.SCREEN)
        fifth.dispatch.geometry()
    groups = [final.limits(n) for n in extra.OLD_VAL]
    shallow = []
    for i, point in enumerate(POINTS):
        wide = i >= 2
        ref = extra.OLD[i % 2]
        inputs = counts, widths, revised if wide else rates
        anchor = fifth.WIDE_CAPS[i % 2] if wide else ref.jobs
        with redirect_stdout(None):
            old = fifth.continuation(anchor, band, wide, 16)
        intercept, slope = offers[i]
        new = replace(old, intercept=intercept, slope=slope)
        both = Combined(old, new)
        jobs, offset, days = point.jobs, point.offset, 1
        for refine in refinements:
            jobs, offset, next_offer = refine(i, both)
            old, both, days = both, next_offer, days+1
        padding = (final.INTERCEPT+final.SLOPE*final.MAX_A+both.mass_floor)/2+widths[0]/final.HEIGHT
        assert padding < final.DUMMY
        lift = both.exposure(jobs)-old.exposure(jobs)
        print("Density, wide, padding, extra exposure", ref.density, wide, round(padding, 16), round(lift, 10))
        price = matched if wide else D(0)
        control, slow = fifth.plan_at(ref, bill, groups, inputs, jobs, offset, old)
        prior = fifth.price(control, slow, price, days)
        plan, slow = fifth.crossed(control, inputs, groups, jobs-round(lift), both, 12)
        total = fifth.price(plan, slow, price, days+1)
        saved = prior-total
        print("Old, total, saved, %, factor", round(prior, 9), round(total, 9), round(saved, 9),
              round(100*saved/prior, 9), round(prior/total, 10))
        gate = gates[int(wide)]
        print("Required saving, passed", gate, saved >= gate)
        if not wide:
            shallow.append(total)
            continue
        before = shallow[i % 2]
        gain = before-total
        print("Wider gain, %, factor, adverse, +10%, break-even %, extra seconds per batch",
              round(gain, 9), round(100*gain/before, 9), round(before/total, 10),
              round(gain+matched-adverse, 9), round(gain-matched/10, 9),
              round(100*gain/matched, 9), round(gain*shared.YEAR/batches, 9))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all sampling and pricing checks")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        if argv[1:] == ["--moments"]:
            reproduce()
        elif not argv[1:]:
            study()
        else:
            raise SystemExit("The optional --moments flag reconstructs the signed observations.")
