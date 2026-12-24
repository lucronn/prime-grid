"""Price shared-screen extensions per avoided full test on the released depth menu."""
from argparse import ArgumentParser
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from pathlib import Path

from flint import ctx

import gfn_family_four_roots_price as roots


DAY = 86_400_000  # milliseconds
YEAR = 31_557_600_000
BASE = 1350  # 84.375 bits
decimal = roots.decimal


def mean_weight():
    """Enclose (1-exp(-H))/H using ln 2 = 2 atanh(1/3)."""
    terms = 24
    lower = sum(F(2, j*3**j) for j in range(1, 2*terms, 2))
    j = 2*terms+1
    upper = lower + F(2, j*3**j)*F(9, 8)
    hazard = D(2).ln()
    weight = F((1-(-hazard).exp())/hazard)
    bounds = (1/(2*upper), 1/(2*lower))
    assert bounds[0] < weight < bounds[1] and bounds[1]-bounds[0] < F(1, 10**24)
    return weight, bounds


@dataclass(frozen=True)
class Bill:
    plan: roots.margin.Plan
    screen: F
    remainder: F

    def cost(self, weight=1):
        return self.screen + weight*self.remainder


def split(plan, ratio, funded):
    total = roots.price(plan, ratio, funded)
    remainder = plan.bill(roots.height.RATE, 0)
    screen = total-remainder
    # Independent Decimal prefix, retry and setup accounting in milliseconds.
    quote = roots.height.check.quote(plan.windows, D(0), decimal(roots.height.RATE), funded)
    later = plan.windows-2**26
    batches = (later+63)//64
    direct = (later*D("109.9594984375")*decimal(ratio) + batches*D("353.919623"))
    assert abs(direct*D("1.1880153")-decimal(screen)) < D("1e-25")
    assert abs(quote(plan.jobs)-decimal(remainder)) < D("1e-25")
    return Bill(plan, screen, remainder)


def extension(old, new, ratio):
    avoided = old.plan.jobs-new.plan.jobs
    saved = old.remainder-new.remainder
    extra = new.screen-old.screen
    timed = roots.timed(new.plan)-roots.timed(old.plan)
    setup = extra-ratio*timed
    assert min(avoided, saved, timed, setup) > 0
    assert saved-extra == old.cost()-new.cost()
    tie = (saved-setup)/timed
    def repriced(plan, rate):
        return plan.bill(roots.height.RATE, roots.depth.WIDTH)-(1-rate)*roots.timed(plan)

    for sign in (-1, 1):
        rate = tie+sign*F(1, 10**12)
        assert sign*(repriced(new.plan, rate)-repriced(old.plan, rate)) > 0
    days = [round(decimal(value/(DAY*avoided)), 6) for value in (extra, saved, saved-extra)]
    print("depth, avoided, grants saved, days per job (screen, saved, net), net years, tie",
          new.plan.tick/16, avoided, old.plan.grants-new.plan.grants, *days,
          round(decimal((saved-extra)/YEAR), 6), round(decimal(tie), 9))


def report(density, plans, scores, funded):
    weight, bounds = mean_weight()
    print("Yield and proxy weight", density, round(decimal(weight), 15))
    assert sorted(p.tick for p in plans) == list(range(82*16, 85*16+1))
    for plan in plans:
        previous, current = scores[plan.tick]
        assert previous < roots.height.TARGET <= current
    for ratio in (F(1), roots.POOLED):
        bills = {p.tick: split(p, ratio, funded) for p in plans}
        cap = min(bills.values(), key=Bill.cost)
        mean = min(bills.values(), key=lambda b: b.cost(weight))
        for other in bills.values():
            if other != mean:
                assert all(mean.cost(w) < other.cost(w) for w in bounds)
        reference = {BASE: "92111.947095", 1356: "91713.095333"} if density == 1 else {
            BASE: "93026.201518", 1356: "92623.246357"}
        assert cap.plan.tick == (BASE if ratio == 1 else 1356)
        assert round(decimal(cap.cost()/YEAR), 6) == D(reference[cap.plan.tick])
        print("Timed ratio", round(decimal(ratio), 9))
        for winner in (cap, mean):
            plan = winner.plan
            previous, current = scores[plan.tick]
            print("depth, jobs, screen, cap, mean, score bracket", plan.tick/16, plan.jobs,
                  round(decimal(winner.screen/YEAR), 6), round(decimal(winner.cost()/YEAR), 6),
                  round(decimal(winner.cost(weight)/YEAR), 6), round(previous, 16), round(current, 16))
        print("Cap increase, proxy saving in years", round(decimal((mean.cost()-cap.cost())/YEAR), 6),
              round(decimal((cap.cost(weight)-mean.cost(weight))/YEAR), 6))
        for tick in (1351, 1356, 1360):
            extension(bills[BASE], bills[tick], ratio)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs=3, help="40-bit live z and both rank files")
    with ctx.workprec(224), localcontext() as context:
        context.prec = 70
        for scenario in roots.plans_for(parser.parse_args().paths):
            report(*scenario)
