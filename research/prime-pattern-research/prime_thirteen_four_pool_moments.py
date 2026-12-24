"""What distributional assumptions suffice for the one-pick pooled forecast?"""

from fractions import Fraction as F
from math import comb

from flint import arb, ctx

from prime_thirteen_four_bins import M, RATES, TARGET, ball
from prime_thirteen_four_pools import CUT, FALSE, ROWS, weighted
from prime_thirteen_four_pools_check import failure


def differences(values):
    """Coefficients in the binomial basis at the start of the sample."""
    out = []
    while values:
        out.append(values[0])
        values = [b-a for a, b in zip(values, values[1:])]
    return out


def moments(law, depth):
    assert sum(law.values()) == 1 and min(law.values()) >= 0
    return [sum(prob*comb(h, j) for h, prob in law.items()) for j in range(depth+1)]


def extremum(prob, floors):
    prior = [comb(M, j)*prob**j for j in range(5)]
    coeff = differences(floors)
    assert all((-1)**(j+1)*coeff[j] > 0 for j in range(1, 5))

    def polynomial(n):
        return sum(c*comb(n, j) for j, c in enumerate(coeff))

    assert [polynomial(n) for n in range(5)] == floors
    shifted = differences([polynomial(n) for n in range(4, 9)])
    assert shifted[0] == 0 and max(shifted[1:]) < 0
    center = sum(c*b for c, b in zip(coeff, prior, strict=True))
    slope = sum(abs(c)*b for c, b in zip(coeff, prior, strict=True))
    limit = (center-TARGET)/slope
    assert F(".01") < limit < F(".1")
    print("Shifted coefficients", [float(x) for x in shifted])
    print("Exact moments floor, 1% disturbance, critical relative tolerance",
          *(float(x) for x in (center, center-slope/100, limit)))
    for delta in (0, F(1, 100), limit, limit+F(1, 10**6)):
        bad = [b*(1+(-1)**j*delta) if j else b for j, b in enumerate(prior)]
        law = {n: sum((-1)**(j-n)*comb(j, n)*bad[j] for j in range(n, 5))
               for n in range(5)}
        assert moments(law, 4) == bad
        value = sum(law[n]*floors[n] for n in law)
        assert value == center-slope*delta
        assert (value >= TARGET) == (delta <= limit)
        if delta == limit:
            print("Critical count probabilities", *(float(x) for x in law.values()))

    # Put all third-moment mass on a rare 64-winner event.
    many = prior[3]/comb(64, 3)
    two = prior[2]-comb(64, 2)*many
    one = prior[1]-2*two-64*many
    law = {0: 1-one-two-many, 1: one, 2: two, 64: many}
    assert moments(law, 3) == prior[:4]
    assert 1-law[0] < F(1, 2)
    print("Three-wise counterexample, occupancy and mass at 64", float(1-law[0]), float(many))


def simple_control(prob):
    """Use only one designated winner, discard all with three or more, no score ordering."""
    p = ball(prob)
    r = 1-FALSE
    active_pass = sum(comb(ROWS, j)*r**j*FALSE**(ROWS-j) for j in range(CUT, ROWS+1))
    total = arb(0)
    for h in (1, 2):
        mass = comb(M, h)*p**h*(1-p)**(M-h)
        total += mass*ball(active_pass*(1-failure(M, h, CUT, FALSE)))
    assert total > ball(TARGET)
    print("Independent four-coordinate lower check, using H=1 or 2 only", float(total))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the primal and dual checks")
    with ctx.workprec(224):
        floors = [F(0), *(weighted(h, FALSE, 1)[CUT] for h in (1, 2, 3)), F(0)]
        for name, rate in RATES.items():
            print(name)
            extremum(rate, floors)
            simple_control(rate)
