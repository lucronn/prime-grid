"""Project out the unknown sign bias and certify residual sampling noise on the GFN grid."""

from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from itertools import combinations, product
from math import prod

from flint import arb, ctx

import gfn_wave_sum as summed
from gfn_wave_sum import GRAM, M, N, fifth, final


PAIRS = N//2
GAP = D(".000217")
MAX_A = D(".002")
PRIOR = ((1_569_554, "0"), (1_585_421, "-.75"), (1_562_600, "-.75"), (1_578_397, "-.25"))


def matching_controls():
    """Compare the entropy estimate with literal weighted perfect matching sums."""
    cases = equalities = 0
    for n, base in ((4, 4), (6, 1)):
        edges = list(combinations(range(n), 2))

        def matchings(vertices):
            if not vertices:
                yield ()
                return
            for other in vertices[1:]:
                edge = edges.index((vertices[0], other))
                rest = tuple(j for j in vertices[1:] if j != other)
                for tail in matchings(rest):
                    yield (edge,)+tail

        covers = list(matchings(tuple(range(n))))
        assert len(covers) == prod(range(1, n, 2))
        scale = n*(n-2)
        for weights in product(range(base+1), repeat=len(edges)):
            if n == 4:
                exact = sum(weights[a]*weights[b] for a, b in covers)
            else:
                exact = sum(weights[a]*weights[b]*weights[c] for a, b, c in covers)
            lhs = exact*scale**(n//2)
            rhs = prod(scale*base+k*(2*sum(weights)-n*base) for k in range(0, n, 2))
            assert lhs <= rhs
            equalities += lhs == rhs
            cases += 1
    assert (cases, equalities) == (48_393, 35)
    print("Matching checks and equalities", cases, equalities)


def trace_bound():
    risk = arb(10**9).log()
    kappa = arb(N-1)/(N-2)*(1-(1+arb(N-1).log()/2)/PAIRS)
    assert kappa > arb(".9997")
    observed = arb(GRAM.OBSERVED[83][3])/M**2
    mean = (4*observed+risk)/(arb(".9997")*(1-arb(-4).exp()))
    empirical = (1+(N-1)*mean/PAIRS)/N
    assert empirical < arb(".000716553")
    limit = arb(".000951")
    x, p = arb(".000716553").sqrt(), limit.sqrt()
    divergence = x*(x/p).log()+(1-x)*((1-x)/(1-p)).log()
    assert 0 < x < p < 1 and M*divergence > risk
    print("Matching, empirical, KL exponent", kappa.str(16), empirical.str(16), (M*divergence).str(16))
    return limit


def log_determinant(u, limit):
    """Lower bound half the log determinant after removing at most two directions."""
    z = 2*u*limit
    value = (1+z).log()
    a = (2*value-z/(1+z))/(2*limit)
    b = (value-z/(1+z))/(2*limit**2)
    assert b > 0
    return a-b*limit-a*a/(2*b)


def noise_bound(limit):
    s = arb(160)
    thresholds = (3, 4, 5, 6, 8, 10, 12, 15, 18, 21)
    factors = [1-2*s*a*a/(3*M) for a in thresholds]
    assert 1 > factors[0] and factors[-1] > 0
    integrals = [(-log_determinant(s*k, limit)).exp() for k in factors]+[arb(1)]
    bound = integrals[0]
    for a, tilted in zip(thresholds, integrals[1:], strict=True):
        density = (-arb(a*a)/2).exp()/(2*arb.pi()).sqrt()
        bound += tilted*8*s*s*a*density/M
    target = arb(".727")
    assert -bound.log()-s*target > arb(10**9).log()
    print("Negative log Gaussian bound and tail", (-bound.log()).str(17), (bound*(s*target).exp()).str(17))
    return target


def gap_bound(target):
    # These signed moments are checked on the original vector by gfn_wave_sum.py --moments.
    _, negative, positive, _ = GRAM.OBSERVED[83]
    squares = arb(4_722_334_280)/N
    sample = (arb(negative+positive)/N-(squares-target*M).sqrt())/(4*M)
    maximum = arb(1089)/(2*M)
    theta = 25
    log_lower = (1+theta*maximum).log()*sample/maximum-arb(10**11).log()/N
    gap = (log_lower.exp()-1)/theta
    # Include the preliminary matching argument at t=2 as well as t=4.
    assert gap > arb(str(GAP)) and 4*D("1e-9")+200*D("1e-11") < fifth.REVIEW
    print("Sample and population gap", sample.str(18), gap.str(18))


def restrict_deficit():
    """Use one already protected alternative and minimize each ratio at its own MLE."""
    end = 83+(arb(5)/4).log()/arb(2).log()
    last = 83+(arb(13)/8).log()/arb(2).log()
    targets = (2*(arb(83)/79).log(), 2*(end/83).log(), 2*(last/end).log())
    count = arb(0)
    for rows, h in zip(fifth.streams(), targets, strict=True):
        for trials, hits, scale in rows:
            p = h*scale.denominator/scale.numerator
            x = arb(hits)/trials
            assert 0 < x < 1 and 0 < p < 1
            count += hits*(p/x).log()+(trials-hits)*((1-p)/(1-x)).log()
    stake = arb(".8")
    phi = -4*((1-stake/2).log()+stake/2)
    loss = summed.log_charge(summed.ROW, stake/(2*N))+M*phi*summed.pair_bound()
    total = M*stake*arb(str(MAX_A))-loss+count
    assert total > arb(10**9).log()
    print("Worst count log, log at deficit ceiling", count.str(16), total.str(16))


@dataclass(frozen=True)
class Noise:
    prior: summed.Combined

    @property
    def sample_risk(self):
        return self.prior.sample_risk+fifth.REVIEW

    @property
    def mass_floor(self):
        # Even the new slope at the restricted endpoint fits the former allowance.
        assert MAX_A+GAP < final.MAX_A
        return self.prior.mass_floor

    def affine_exposure(self, k):
        term = self.prior.new
        boundary = term.boundary

        def at(a):
            early = final.MASS_FLOOR*(fifth.Q-fifth.SCALE*a)
            middle = (final.INTERCEPT+final.SLOPE*a)*(boundary-fifth.Q)
            last = (term.intercept+term.slope*(a+GAP))*(k-boundary)
            return (early+middle+last)/2

        # Extending the new line below the boundary costs more per missing row
        # than the original line for each fixed a. This avoids an upward jump.
        assert term.intercept+term.slope*GAP > final.INTERCEPT and term.slope > final.SLOPE
        return min(at(D(0)), at(MAX_A))-final.exposure_sum(k)

    def exposure(self, k):
        return max(self.prior.exposure(k), self.affine_exposure(k))


def refine(index, prior):
    jobs, offset = PRIOR[index]
    return jobs, offset, Noise(prior)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the probability and schedule checks")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        matching_controls()
        gap_bound(noise_bound(trace_bound()))
        restrict_deficit()
        summed.study(refine, gates=(4, 4))
