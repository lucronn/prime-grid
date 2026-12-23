"""Price continuous interval timings on the shared and 32-way width budgets."""

from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext
from functools import cache
from hashlib import sha256

from flint import ctx

import gfn_wave_quantile as quantile
import gfn_wave_quantile_audit as audit
import gfn_wave_shared as shared
from gfn_inverse_price import BOUNDARY, DRAW_MS, EXPORT_MS, PREMIUM


REFERENCE = (*shared.RATES, DRAW_MS, EXPORT_MS)
EXPECTED = (D("112729.032848"), D("113852.375993"))


@cache
def _plans():
    """Recover the verified costs and passing schedules once from the archived endpoints."""
    if not __debug__:
        raise RuntimeError("enable schedule and price checks")
    with localcontext() as decimal, ctx.workprec(192), redirect_stdout(None):
        decimal.prec = 60
        digest = sha256(quantile.DATA.read_bytes()).hexdigest()
        assert digest == "3214cc23807e2a86dbf873e98914850d625966e7342af0af911b6fdf49659da6"
        shared.final.wave.certify()
        floors = shared.prefix_floors()
        counts, widths = audit.read_endpoints()
        rates = quantile.floors(counts, floors)
        groups = audit.late_limits()
        bill = replace(shared.tariff(4, shared.carry.prices()), screen=shared.SCREEN)
        assert bill.overhead >= 318*BOUNDARY
        assert widths[0] < shared.P < shared.carry.MIXED
        coarse, fine = [], []
        for ref, expected in zip(quantile.BASELINES, EXPECTED, strict=True):
            previous = shared.Campaign(ref.density, ref.jobs, ref.jobs, ref.retries, ref.required,
                                       ref.width, 3*ref.jobs, ref.blocks, bill)
            old = shared.crossing(ref, floors, previous, groups, radius=1)[0][0]
            plan = shared.crossing(ref, rates, old, groups, counts, widths, radius=800)[0][0]
            assert (old.jobs, old.width, old.high, old.retries) == (
                ref.jobs, ref.width, ref.blocks, ref.retries)
            assert abs(old.price(*REFERENCE).total+3*shared.final.DAY-ref.total) < D("1e-8")
            assert round(plan.price(*REFERENCE).total+4*shared.final.DAY, 6) == expected
            coarse.append(old)
            fine.append(plan)
        return tuple(coarse), tuple(fine)


def _price(plan, fees):
    """Maximize the shared width charge over every possible retained length."""
    total = plan.price(*fees).total
    mixed, plain = fees[:2]
    if plain >= mixed:
        # The upper moved-block cap applies to every sublist and a vacancy saves P.
        return total

    # At length T the schedule guarantees 3T moved blocks and width credit
    # max(0, G-(C-T)P). The resulting upper charge is affine on each side of
    # T=C-G/P and increasing on the zero-credit side. Check both adjacent
    # integers and the full cap, retaining every retry and fixed charge.
    missing, leftover = divmod(plan.width, shared.P)
    first = plan.jobs-missing
    for jobs, width in ((first, leftover), (first-1, 0)):
        shorter = replace(plan, jobs=jobs, width=width, low=3*jobs)
        total = max(total, shorter.price(*fees).total)
    return total


def _totals(plans, days, fees):
    with localcontext() as decimal:
        decimal.prec = 60
        rates = tuple(map(D, fees))
        return tuple(_price(plan, rates)+days*shared.final.DAY for plan in plans)


def prices(mixed, plain, draw, export):
    """Return nominal and .99-density Decimal T4-years for the 32-way plan, fees in ms."""
    return _totals(_plans()[1], 4, (mixed, plain, draw, export))


def shared_prices(mixed, plain, draw, export):
    """Return both original eight-group shared totals for the same four ms fees."""
    return _totals(_plans()[0], 3, (mixed, plain, draw, export))


def controls():
    mixed, plain, draw, export = REFERENCE
    for plans, method, days in zip(_plans(), (shared_prices, prices), (3, 4), strict=True):
        for m, p in ((mixed, plain), (plain, mixed), (mixed, mixed), (mixed, mixed/4)):
            fees = (m, p, draw, export)
            totals = method(*fees)
            for plan, total in zip(plans, totals, strict=True):
                full = plan.price(*fees).total+days*shared.final.DAY
                if p == mixed/4:
                    assert total > full
                else:
                    assert total == full
                # Exhaust all lengths of a smaller plan with a fractional breakpoint.
                toy = replace(plan, jobs=17, low=51, high=91, width=5*shared.P//2)
                candidates = []
                for jobs in range(toy.jobs+1):
                    width = max(0, toy.width-(toy.jobs-jobs)*shared.P)
                    row = replace(toy, jobs=jobs, low=3*jobs, high=min(9*jobs, toy.high), width=width)
                    candidates.append(row.price(*fees).total)
                assert _price(toy, fees) == max(candidates)
            print(method.__name__, "mixed, plain ms", m, p, "T4-years",
                  *(round(x, 9) for x in totals))
        baseline = method(*REFERENCE)
        raised = method(mixed, plain, draw+1, export+2)
        for plan, old, new in zip(plans, baseline, raised, strict=True):
            calls = 318*plan.jobs+PREMIUM*plan.retries
            delta = calls*(683+2*684)/(1000*shared.YEAR)
            assert abs(new-old-delta) < D("1e-40")


if __name__ == "__main__":
    with localcontext() as decimal:
        decimal.prec = 60
        controls()
