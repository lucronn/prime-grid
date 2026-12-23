"""Use the actual loop-path counts at fixed fourth-moment quotas."""

from decimal import Decimal as D, ROUND_CEILING, localcontext

from gfn_aligned_octet_dispatch import tile_paths
from gfn_aligned_octet_moment import fourth_ceiling, supply_score
from gfn_aligned_octet_placement import BARRIER_US, LANES, PER_STEP_US, WORK
from gfn_aligned_octet_price import V_RATES, V_TOTALS
from gfn_aligned_octet_quota import (DEPTH, EARLY, FEE, LIVE, PLAIN, PROBABILITY, TARGETS,
                                     YEAR, carry, proof_cost)


STEP = D(str(PER_STEP_US))
BARRIER = D(str(BARRIER_US))
HALF_WEIGHT = STEP*20480/WORK
PLANES = 11*(1 << 17)
ENDPOINT = STEP*(9*PLANES+8*LANES)/WORK
ROOT_DEBIT = D("126.335300")
REFERENCE = {"minimum": D("225546.375"), "maximum": D("231268.750")}
SLICES = (33, 32)


def paths(a):
    # Bootstrap and idle costs from the emitted full-loop profiles.
    return {"entry": 326, "idleC": 13, "idleI": 23, "I": 881, "F": 899,
            "C": 628 if a == 1 else 630, "B": D("665.375") if a == 1 else D("667.4375")}


def relaxation(a):
    """A price per role that cannot exceed the maximum SM load plus a barrier."""
    p = paths(a)
    barrier = BARRIER/HALF_WEIGHT
    inverse = (p["I"]+p["idleC"]+barrier)/40
    forward = (p["F"]+p["idleC"]+barrier)/40
    premium = p["C"]-p["idleC"]-8*(forward-inverse)
    for step in (0, 1):
        for i in range(41):
            for f in range(41-i):
                # Minimum possible peak ignoring the cost of the idle lower halves.
                base = p["F"] if f else p["I"] if i else 0
                lower = base+p["idleC"]
                if step:
                    paired = p["F"] if f > 8 else p["I"] if i+f > 8 else 0
                    lower = max(lower, paired+p["C"])
                assert i*inverse+f*forward+step*premium <= lower+barrier+D("1e-45")
    cost = 2816*(inverse+forward)+128*premium
    before = (REFERENCE["minimum"]+130*barrier-cost)*HALF_WEIGHT
    print("A, relaxed maximum gain, after fixed debit", a, round(before, 6),
          round(before-ROOT_DEBIT, 6))
    return before


def load_gains(reference):
    # Outer phases use the larger carry cost in mixed and the unit multiplier in plain.
    values = []
    for a in (3, 1):
        h = tile_paths(paths(a))
        assert h == (D("212493.4375") if a == 3 else D("212237.375"))
        values.append((reference-h)*HALF_WEIGHT-16*BARRIER)
    return tuple(values)


def new_rates(internal, middle_credit):
    rates = V_RATES[1:]
    out = []
    for t, length, gain in zip(rates, SLICES, internal, strict=True):
        saving = (gain*(length-1)-ENDPOINT)/length+STEP*PLANES*middle_credit/WORK
        out.append(t-saving/1000)
    assert 0 < out[0] < out[1]
    return out


def study():
    windows = int((D(2)**(DEPTH-44)).to_integral_value(rounding=ROUND_CEILING))
    bits = 44+D(windows).ln()/D(2).ln()
    late = (windows-(1 << 26))*FEE/YEAR
    moment = fourth_ceiling(LIVE)
    mixed, overhead, retry, fixed = proof_cost(
        942856113619723935324372560386171812349739009,
        1136119556520794264209259743558914178603810817, D("18.919517"))
    print("Endpoint debit per slice, middle credit per step, worst debit, in us",
          *(round(x, 6) for x in (ENDPOINT, STEP*PLANES*42/WORK, ROOT_DEBIT)))
    for name, old in REFERENCE.items():
        print(name, "mixed and plain pre-traffic us", *(round(x, 6) for x in load_gains(old)))
    relaxed = tuple(relaxation(a) for a in (3, 1))
    for density, jobs in ((D(1), 1_600_003), (D(".99"), 1_616_166)):
        target, historical, _ = TARGETS[density]
        prob = density*PROBABILITY*bits
        score, starts, _ = supply_score(jobs, prob, moment)
        assert supply_score(jobs-1, prob, moment)[0] < target <= score
        other = (fixed+jobs*overhead+starts*retry+3*86400)/YEAR+EARLY
        plain = jobs*PLAIN+D("1.05")*starts*carry.SPAN
        mixed_steps = D(jobs)*mixed
        cost_us = (mixed_steps*32/33+plain*31/32)/(10**6*YEAR)

        def price(rates, factor):
            m, p = rates
            assert p > m > 0
            return (mixed_steps*m+plain*p)/(1000*YEAR)+other+factor*late

        print("Density, score, starts, cost per extra internal us", density,
              round(score, 13), starts, round(cost_us, 6))
        print("Placement, conversion, middle credit, totals at .62 and full,"
              " historical % saving, speedup, us headroom at .62 and full, vs V years at .62")
        for label, gains in (("minimum", load_gains(REFERENCE["minimum"])),
                             ("maximum", load_gains(REFERENCE["maximum"])),
                             ("relaxed", relaxed)):
            for fraction in (D(1), D(".25")):
                internal = tuple(x-fraction*ROOT_DEBIT for x in gains)
                for credit in (0, 42):
                    rates = new_rates(internal, credit)
                    costs = [price(rates, factor) for factor in (D(".62"), D(1))]
                    slack = [(historical-c)/cost_us for c in costs]
                    for factor, headroom in zip((D(".62"), D(1)), slack, strict=True):
                        optimum = new_rates([x-headroom for x in internal], credit)
                        assert abs(price(optimum, factor)-historical) < D("1e-45")
                    saved = 100*(1-costs[0]/historical)
                    values = [*costs, saved, historical/costs[0], *slack, V_TOTALS[density]-costs[0]]
                    print(label, fraction, credit, *(round(x, 6) for x in values))
                    if fraction == 1:
                        assert slack[0] < 0
        baseline = price(V_RATES[1:], D(".62"))
        expected = D("114975.848") if density == 1 else D("116119.267")
        assert abs(baseline-expected) < D(".00051")
        print("Control at transferred V rates", round(baseline, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    with localcontext() as context:
        context.prec = 60
        study()
