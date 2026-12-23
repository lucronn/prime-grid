"""Apply two hypothesis-specific sign products to the archived GFN count likelihoods."""

from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import prod

from flint import arb, ctx

import gfn_wave_noise as noise
from gfn_wave_noise import GRAM, M, N, fifth, final, summed


SAMPLE = fifth.extra.sample
GRID = 2*SAMPLE.SIZE**2
SWITCH = D(".001")
PRIOR = ((1_569_478, "-.5"), (1_585_346, "-.25"), (1_562_525, "-.25"), (1_578_322, "0"))


def magnitude_ceiling():
    """Bound what the full set of magnitudes could certify with the existing mean constraint."""
    _, positive, negative, _ = GRAM.OBSERVED[83]
    total = arb(positive+negative)/N
    residual = (arb(4_722_334_280)/N-arb(".727")*M).sqrt()
    ceiling = (total-residual)/(4*M)+arb(3*1089)/(2*M*N)
    assert ceiling < arb(".000254196")
    for (cap, _), point in zip(PRIOR, summed.POINTS, strict=True):
        _, slope = summed.coefficients(point, summed.pair_bound())
        lift = (ceiling-arb(str(noise.GAP)))*arb(str(slope))*cap/2
        assert lift < 14
        print("Magnitude-only ceiling, cap and extra log exposure", ceiling.str(14), cap, lift.str(12))

    cases = strict = 0
    for capacities in product(range(1, 5), repeat=4):
        binary = [(sum(part), prod(1+x for x in part))
                  for part in product(*[(0, y) for y in capacities])]
        for required in range(1, sum(capacities)+1):
            exact = min(cost for size, cost in binary if size >= required)
            left, factor = required, 1
            for y in sorted(capacities, reverse=True):
                if left <= y:
                    break
                factor *= 1+y
                left -= y
            bound = factor**y*(1+y)**left
            assert bound <= exact**y
            strict += bound < exact**y
            cases += 1
    assert 0 < strict < cases
    print("Binary allocation tests, strict fractional gaps", cases, strict)


def chronological_controls():
    """Enumerate conditional count and sign factors for both choices in each region."""
    checks = paths = 0
    for active in product((False, True), repeat=2):
        outcomes = []
        for bits in product((0, 1), repeat=4):
            mass = F(1)
            values = [F(1), F(1)]
            levels = []
            for stage, bit in enumerate(bits):
                p = F(1+sum(bits[:stage]), stage+2)
                probability = p if bit else 1-p
                mass *= probability
                if stage % 2 == 0:
                    for i, q in enumerate((F(1, 4), F(2, 3))):
                        values[i] *= (q if bit else 1-q)/probability
                elif active[stage//2]:
                    ratio = (1-F(3, 4)*bit)/(1-F(3, 4)*p)
                    values = [v*ratio for v in values]
                levels.append(sum(values))
            outcomes.append((mass, levels))
        paths += len(outcomes)
        for i in range(4):
            assert sum(p*levels[i] for p, levels in outcomes) == 2
        for threshold in {max(levels) for _, levels in outcomes}:
            crossing = sum(p for p, levels in outcomes if max(levels) >= threshold)
            assert threshold*crossing <= 2
            checks += 1
    # Erase a first-stage loss after seeing it, then take a second fair bet.
    fair = (F(3, 2), F(1, 2))
    wins = sum(max(1, a)*max(1, b) >= F(3, 2) for a, b in product(fair, repeat=2))
    assert sum(fair) == 2 and F(wins, 4)*F(3, 2) > 1
    print("Chronological paths, crossing thresholds", paths, checks)


@dataclass(frozen=True)
class Band:
    mass: D
    deficit: D
    gradient: D
    charge: D

    @property
    def log_floor(self):
        return self.gradient*self.deficit-self.charge

    def bonus(self, x):
        return min(self.mass*GRID*(self.deficit-SWITCH)/2, x*self.log_floor)


def kl(x, p):
    return x*(x/p).log()+(1-x)*((1-x)/(1-p)).log()


@cache
def certify(index):
    """Recheck all four measured endpoints and the activation inequality for one band."""
    observed = (SAMPLE.OBSERVED, fifth.extra.OBSERVED)[index]
    m, deficit, peak, positive = observed
    rows = SAMPLE.ROWS
    trials, accepted, scale = fifth.streams()[index+1][0]
    assert m == accepted and trials == SAMPLE.TRIALS
    normalizer = arb(scale.numerator)/scale.denominator
    raw = arb(GRID)/fifth.SCALE*arb(".13")*M*normalizer/(arb(str(final.MASS_FLOOR))*trials)
    stake = arb(27 if index == 0 else 32)/1000
    assert abs(stake-raw) < arb(".0005") and m*stake < arb("1.95")*rows
    limit = arb(".05")
    risk = arb(10**9).log()
    mass = (".00760143881745", ".00878699945115")[index]
    p = arb(mass)/normalizer
    x = arb(m)/trials
    assert 0 < p < x < 1 and trials*kl(x, p) > risk
    maximum = arb(peak)/(2*m)+((risk+arb(rows).log())/(2*m)).sqrt()
    assert maximum < limit
    v = arb((".000806885489500", ".000813730032250")[index])
    x = arb(positive)/(m*SAMPLE.PAIRS)
    assert 0 < x < 4*v < 1 and SAMPLE.PAIRS*kl(x, 4*v) > risk

    def parameters(lam):
        rho = (1-(-limit*m*lam/rows).exp())/limit
        assert 0 < rho < 2
        phi = -4*((1-lam/2).log()+lam/2)
        cost = lam*deficit/(2*rows)+m*phi*v
        return rows*rho, cost

    gradient, charge = parameters(stake)
    upper = (".002046745514357", ".00208715416429")[index]
    g, c = parameters(arb(".9"))
    assert (1-(-(risk+c)/rows).exp())*rows/g < arb(upper)
    g0 = ("1225.700194303375", "1399.954520697794")[index]
    c0 = ("1.155246612956", "1.348383625895")[index]
    assert gradient > arb(g0) and charge < arb(c0)
    item = Band(D(mass), D(upper), D(g0), D(c0))
    assert item.gradient*SWITCH > item.charge and SWITCH < item.deficit
    print("Band, pilot, gradient, charge, log at switch",
          index, raw.str(14), gradient.str(18), charge.str(17), item.gradient*SWITCH-item.charge)
    return item


@dataclass(frozen=True)
class LateSigns:
    prior: noise.Noise
    bands: tuple[Band, ...]
    multiplier: D

    @property
    def sample_risk(self):
        return self.prior.sample_risk+fifth.REVIEW

    @property
    def mass_floor(self):
        term = self.prior.prior.new
        previous = final.INTERCEPT+final.SLOPE*final.MAX_A
        upper = term.intercept+term.slope*(noise.MAX_A+noise.GAP)
        upper += sum(b.log_floor for b in self.bands)/self.multiplier
        return max(self.prior.mass_floor, upper-previous)

    def exposure(self, k):
        boundary = self.prior.prior.new.boundary
        x = max(D(0), k-boundary)/(2*self.multiplier)
        improved = self.prior.affine_exposure(k)+sum(b.bonus(x) for b in self.bands)
        return max(self.prior.exposure(k), improved)


def refine(index, prior):
    jobs, offset = PRIOR[index]
    point = summed.POINTS[index]
    bands = tuple(certify(j) for j in range(len(point.masses)-1))
    assert bands[-1].deficit*GRID == prior.prior.new.boundary
    return jobs, offset, LateSigns(prior, bands, D(point.multiplier))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the probability and schedule checks")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        magnitude_ceiling()
        chronological_controls()
        certify(0)
        certify(1)
        summed.study(noise.refine, refine, gates=(3, 6))
