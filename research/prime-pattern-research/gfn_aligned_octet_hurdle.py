"""Rate requirements for the cooperative ring at the two fourth-moment quotas."""

from decimal import Decimal as D, ROUND_CEILING, localcontext

from gfn_aligned_octet_moment import fourth_ceiling, supply_score
from gfn_aligned_octet_price import V_RATES, V_TOTALS
from gfn_aligned_octet_quota import (DEPTH, EARLY, FEE, LIVE, PLAIN, PROBABILITY, TARGETS,
                                     YEAR, carry, proof_cost)


def study():
    windows = int((D(2)**(DEPTH-44)).to_integral_value(rounding=ROUND_CEILING))
    bits = 44+D(windows).ln()/D(2).ln()
    late = (windows-(1 << 26))*FEE/YEAR
    moment = fourth_ceiling(LIVE)
    mixed, overhead, retry, fixed = proof_cost(
        942856113619723935324372560386171812349739009,
        1136119556520794264209259743558914178603810817, D("18.919517"))
    _, m, p = V_RATES
    for density, jobs in ((D(1), 1_600_003), (D(".99"), 1_616_166)):
        probability = PROBABILITY*density*bits
        target, historical, _ = TARGETS[density]
        score, starts, _ = supply_score(jobs, probability, moment)
        assert supply_score(jobs-1, probability, moment)[0] < target <= score
        other = (fixed+jobs*overhead+starts*retry+3*86400)/YEAR + EARLY
        extra = D("1.05")*starts*carry.SPAN
        phases = (jobs*(m*mixed + p*PLAIN) + extra*max(m, p))/(1000*YEAR)
        spans = jobs*318 + D("1.05")*starts
        export_ms = spans*684/(1000*YEAR)
        redraw_ms = spans*683/(1000*YEAR)
        print("Density, delivery, charges per extra export and redraw ms", density,
              round(score, 13), round(export_ms, 8), round(redraw_ms, 8))
        for factor in (D(".62"), D(1)):
            nonphase = other + factor*late
            total = phases+nonphase
            print("Late factor, arithmetic and complete V-rate price", factor, round(phases, 6),
                  round(total, 6))
            for label, budget in (("V", V_TOTALS[density]), ("earlier", historical)):
                cut = (total-budget)/phases
                assert 0 < cut < 1 and abs(nonphase+phases*(1-cut)-budget) < D("1e-45")
                # Equal fractional reductions in both phases. Ordinary exit stays fixed.
                mixed_us = m*cut*1000*33/32
                plain_us = p*cut*1000*32/31
                print(label, "required cut %, per mixed and plain internal launch us",
                      round(100*cut, 7), round(mixed_us, 4), round(plain_us, 4))
                for rate, length, us in ((m, 33, mixed_us), (p, 32, plain_us)):
                    actual = rate-(length-1)*us/(1000*length)
                    assert abs(actual-rate*(1-cut)) < D("1e-50")
            for cut in (D(".02"), D(".03")):
                price = total-cut*phases
                print("Cut %, price, saved % vs earlier, speedup, extra export ms allowed",
                      cut*100, *(round(v, 7) for v in (price, 100*(1-price/historical),
                                                      historical/price, (historical-price)/export_ms)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the quota and price checks")
    with localcontext() as context:
        context.prec = 60
        study()
