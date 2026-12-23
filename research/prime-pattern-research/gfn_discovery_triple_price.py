"""Charge merged verification in triples against the revised two-span plan."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from math import factorial

from flint import ctx

import gfn_discovery_pair_tickets as pair
from gfn_discovery_pair_price import ALARM, PENULTIMATE, TERMINAL, PRODUCT, SECOND, SQUARE
from gfn_discovery_triple_scan import max_cost


GROUPS = 99
SINGLES = 318-3*GROUPS
EXPONENT = pair.RISK_EXPONENT
DAY = 86_400


@dataclass(frozen=True)
class Policy:
    distributed: bool
    first_only: bool


def hazards(d, inflation, policy):
    mean = pair.intensity(d, inflation)
    order = 2//d+1
    u, q, _, _ = pair.parameters(d, inflation)
    v = (3*mean)**order/factorial(order)+3*ALARM
    if policy.distributed and d == 1:
        # Three in one dispatch, or at least two in one and one in a different dispatch.
        v = (D(3)/6+6*D(1)/2)*mean**3+3*ALARM
    return mean, u, q, v


def hazard(jobs, d, inflation, policy):
    _, u, q, v = hazards(d, inflation, policy)
    prime = GROUPS*v+SINGLES*q+(9*GROUPS+SINGLES)*u*q/(1-u)
    quarantine = 318*jobs*u**pair.PAID
    return prime+quarantine+6*(-D(EXPONENT)).exp()


def reserve(jobs, inflation, policy):
    """Joint fixed point for the number of marked units and the repair pool."""
    slots = tickets = 0
    while True:
        needs = []
        for d in (1, 2):
            mean, u, q, v = hazards(d, inflation, policy)
            # Preassign the first paid A label in each triple whether used or not.
            # Two original faults, or one original incident and an incident on
            # that first repair. Do not condition on which positions were used.
            surcharge = D("4.5")*mean**2+3*ALARM+3*u*u if d == 1 else 3*u
            if d == 1 and policy.first_only:
                # A plus A, B or C in the originals, or A plus its first retry.
                surcharge = D("2.5")*mean**2+3*ALARM+u*u
            mass = GROUPS*jobs*v+(SINGLES*jobs+tickets)*q
            labels = (318*jobs+tickets)*mean
            exceptions = GROUPS*jobs*surcharge
            needs.append((d, labels, exceptions, mass))
        required_slots = max(pair.allowance(mass) for _, _, _, mass in needs)
        required = max(d*pair.allowance(labels)+pair.allowance(exceptions)
                       for d, labels, exceptions, _ in needs)+48*required_slots
        if (required_slots, required) == (slots, tickets):
            break
        assert required_slots >= slots and required > tickets
        slots, tickets = required_slots, required
    tests = []
    for d, labels, exceptions, mass in needs:
        # First denied count in each reserve. Overloads and labels may overlap.
        grant = pair.exponent(labels, pair.allowance(labels)+1)
        excess = pair.exponent(exceptions, pair.allowance(exceptions)+1)
        over = pair.exponent(mass, slots+1)
        _, penultimate, terminal = pair.cap_exponents(jobs, tickets, d, inflation, slots)
        assert PENULTIMATE == 12 and TERMINAL == 12_000
        tests.append((grant, excess, over, penultimate, terminal))
    worst = tuple(min(x) for x in zip(*tests, strict=True))
    assert min(worst) >= EXPONENT
    return tickets, slots, worst


def promote(slots, b):
    """Reserve earlier adjudications and an additional pair for the target."""
    used = 0
    while pair.exponent((slots+1)*b, used+1) < EXPONENT:
        used += 1
    assert pair.tail(slots+1, b, used+1) >= EXPONENT
    assert used == pair.PROMOTIONS
    return used


def delivery(n, density, inflation, b, policy):
    baseline = pair.CASES[density][0]
    blocks = pair.blocks
    grid = blocks.depth.GRID
    spare = blocks.MARGIN-(n-baseline)
    assert 0 < spare <= blocks.MARGIN
    loss = blocks.loss(baseline)*(D(blocks.MARGIN)/spare)**3
    p = grid.PROBABILITY*density*blocks.depth.depth(pair.WINDOWS)
    gross = (1-loss/n)*(1-(1-p)**n)
    danger = max(hazard(n, d, inflation, policy) for d in (1, 2))
    debit = grid.DEBIT + D(3)/((pair.WINDOWS << 22)-1)
    return gross*(1-danger-b-(-D(EXPONENT)).exp())-debit


def crossing(density, inflation, b, target, policy):
    left = pair.CASES[density][0]
    right = left+1000
    while right-left > 1:
        mid = (left+right)//2
        if delivery(mid, density, inflation, b, policy) < target:
            left = mid
        else:
            right = mid
    before = delivery(left, density, inflation, b, policy)
    achieved = delivery(right, density, inflation, b, policy)
    assert before < target <= achieved
    return right, before, achieved


def credit(n, tickets, slots, promotions):
    (s, m), (s3, m3) = max_cost()
    # Include the entire diagnostic path even when the first local fails.
    assert D(3*(s*SQUARE+m*PRODUCT))/SECOND + 20 < 90
    saved = D((3*s-s3)*SQUARE+(3*m-m3)*PRODUCT)/SECOND
    stage = 2+D(32*PRODUCT)/SECOND
    gross = saved*GROUPS*n
    costs = stage*GROUPS*n+90*tickets+2*DAY+(slots+1)*pair.SECONDS
    released = (164-82-2*promotions)*pair.ORDINARY
    return gross, costs, released


def paired(density, inflation, b, archived):
    """Bound the paired comparison from below, including all extra positions."""
    slots = 166 if density == D(".95") and inflation > 1 else pair.SLOTS
    with redirect_stdout(None):
        n, score = pair.matched(density, inflation, b+(-D(EXPONENT)).exp())
        tickets = pair.reserve(n, inflation, slots)
    assert n >= archived[2]
    work = D(archived[5])+(n-archived[2])*pair.MINIMUM_MS
    total = pair.tariff(density, n, tickets, score, work)
    gain, stage, diagnostics, _, day = pair.adjustments(n, tickets, 41)
    released = (164-pair.RETAINED)*pair.ORDINARY
    net = gain-stage-diagnostics-2*day+released-(slots+1)*pair.SECONDS
    return tuple(x-net/pair.YEAR for x in total)


def compare(density, inflation, b, policy):
    baseline, grants = pair.CASES[density][:2]
    target = pair.original_target(density)
    row = next(line for line in pair.BILLS if line[0] == baseline)
    control = pair.tariff(density, baseline, grants, target, D(row[4]))
    previous = paired(density, inflation, b, row)
    n, before, score = crossing(density, inflation, b, target, policy)
    tickets, slots, tests = reserve(n, inflation, policy)
    earlier = promote(slots, b)
    assert n >= row[2]
    work = D(row[5])+(n-row[2])*pair.MAXIMUM_MS
    initial = pair.tariff(density, n, tickets, score, work)
    gross, costs, released = credit(n, tickets, slots, earlier)
    proposed = tuple(x-(gross-costs+released)/pair.YEAR for x in initial)
    savings = tuple(x-y for x, y in zip(control, proposed, strict=True))
    gains = tuple(x-y for x, y in zip(previous, proposed, strict=True))
    # Re-expand the integration bill, including the new charges in place of pairs.
    check = pair.marginal(n, tickets, n-baseline, tickets-grants, work-D(row[4]), slots)
    gain, stage, diagnostics, _, day = pair.adjustments(n, tickets, 41)
    original = gain-stage-diagnostics-2*day+76*pair.ORDINARY-(slots+1)*pair.SECONDS
    offset = (gross-costs+released-original)/pair.YEAR
    assert all(abs(x-check[i//2]-offset) < D("1e-46") for i, x in enumerate(savings))
    print("Density, incident factor, jobs, tickets, slots, earlier",
          density, inflation, n, tickets, slots, earlier)
    print("One fewer, target, achieved", *(round(x, 18) for x in (before, target, score)))
    print("Binding exponents", *(round(x, 6) for x in tests))
    print("Gross, extras, released years", *(round(x/pair.YEAR, 6) for x in (gross, costs, released)))
    print("Triple budget", *(round(x, 9) for x in proposed))
    print("Savings vs reference, vs pair lower bound, normal and slow",
          *(round(x, 9) for x in (*savings[::2], *gains[::2])))
    print("Percent, speedup vs reference, room per group vs pairs (slow)",
          round(100*savings[0]/control[0], 8), round(control[0]/proposed[0], 10),
          round(gains[2]*pair.YEAR/(GROUPS*n), 6))
    return min(gains)


def main():
    pair.seconds_bound()
    b = pair.repeat_bound()
    for policy in (Policy(False, False), Policy(True, False),
                   Policy(False, True), Policy(True, True)):
        print(policy)
        worst = min(compare(density, factor, b, policy) for density in pair.CASES
                    for factor in (D(1), pair.STRESS))
        print("Minimum incremental saving and decision", round(worst, 9), worst > 0)
        assert (worst > 0) == (policy.distributed or policy.first_only)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable recovery and tariff checks")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        main()
