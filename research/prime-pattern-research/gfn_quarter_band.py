"""Reprice the first quarter of band 84 at matched cyclic delivery scores."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext

from flint import ctx

import gfn_cyclic_cap as cyclic
import gfn_quarter_grh as grh
import gfn_quarter_mass as mass
from gfn_cyclic_cap import campaign


def savings(label, before, after, premium):
    saved = before-after
    print(label, "saved years, %, speedup, extra tariff % to break even / save 15",
          *(round(x, 9) for x in (saved, 100*saved/before, before/after,
                                 100*saved/premium, 100*(saved-15)/premium)))
    assert saved > 15


def study():
    """Return the checked plans and extra T4-years for replay at new device rates."""
    schedules = []
    inputs = cyclic.schedule_inputs()
    widths, _, _, first, shortfall = inputs
    second = mass.sign_bound()
    sums = mass.mass_bound(first)
    analytic = grh.floors()
    day = D(cyclic.EXTRA_SECONDS)/campaign.YEAR
    premium = campaign.paired.WORST*D("1.25")*mass.sample.LENGTH/campaign.YEAR
    print("Quarter screen and one day, T4-years", round(premium, 12), round(day, 12))
    # Independently bracketed caps. Test both neighbors of the score crossing.
    caps = ((1_576_881, 1_570_999, 1_570_911, 1_574_560, 1_568_488),
            (1_592_877, 1_586_935, 1_586_846, 1_590_540, 1_584_407))
    for ref, limits in zip(campaign.campaigns(), caps, strict=True):
        n = ref.intended+190
        assert campaign.gram.MIN_LATE <= n <= campaign.PLAN.alpha*campaign.PLAN.counts[-1]
        with redirect_stdout(None):
            base = campaign.prior.phase.build(4, ref.density, campaign.carry.prices())
            _, _, _, shortage, _, fill, gross = campaign.budget.cycle(
                n, ref.density, widths, base.old_price, campaign.PLAN)
        rates = mass.rates(n, first, shortfall, second, sums)
        print("Density, intended, expected shortage bound", ref.density, n, round(shortage, 9))
        target = ref.score
        costs = {}
        labels = ("current", "separate", "joint", "GRH-83", "GRH-quarter")
        for label, cap, removal in zip(labels, limits, rates+analytic, strict=True):
            extra = mass.DEBIT if label in ("separate", "joint") else D(0)
            extended = label in ("separate", "joint", "GRH-quarter")
            args = (ref, inputs, n, removal)
            prior = cyclic.capped_plan(*args, cap-1, fill, gross, extra)[0]
            plan, slow, excess, loss = cyclic.capped_plan(*args, cap, fill, gross, extra)
            if label == "current":
                assert ref.score <= plan.score
                target = plan.score
            assert prior.score < target <= plan.score
            bill = plan.price(cyclic.MIXED, cyclic.PLAIN)
            extra_cost = day+(premium+day if extended else 0)
            costs[label] = bill.total+extra_cost
            schedules.append((label, plan, extra_cost))
            print(label, "removal, C, retries, slow, prior score, score, cost", removal,
                  cap, plan.retries, slow, round(prior.score, 15), round(plan.score, 15),
                  round(costs[label], 9))
            print("Excess, loss, initial, retries, fixed, original screen",
                  excess.str(16), loss, *(round(v, 9) for v in
                  (bill.primary, bill.retries, bill.fixed, bill.screen)))
        for label in ("separate", "joint"):
            savings(label, costs["current"], costs[label], premium)
        savings("GRH only", costs["GRH-83"], costs["GRH-quarter"], premium)
    return schedules


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable matched score and budget checks")
    with localcontext() as decimal, ctx.workprec(192):
        decimal.prec = 60
        study()
