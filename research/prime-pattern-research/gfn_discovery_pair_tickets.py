"""Replay a per-fault reserve and one fresh screen on every paired-search flag."""

from decimal import Decimal as D, localcontext
from itertools import product
from math import comb

from flint import ctx

from gfn_discovery_pair_flags import OUTCOMES, RETRIES, SECONDS, repeat, seconds_bound
from gfn_discovery_pair_price import (
    CASES, PAID, PAIRS, REFERENCE, RISK_EXPONENT, SLOTS, WINDOWS, YEAR, adjustments,
    allowance, blocks, cap_exponents, costs, crossing, exponent, limits, original_target,
    parameters, risk, score,
)
from gfn_discovery_pair_recovery import BILLS, Seen, paired
from gfn_discovery_signed_middle_price import FEES


STRESS = D("1.05")
PROMOTIONS = 3
RETAINED = 82+2*PROMOTIONS
MAXIMUM_MS = 332_824_911*max(blocks.RATES)
MINIMUM_MS = 332_192_429*min(blocks.RATES)
TERMINAL_SECONDS = D("23.362664")
ORDINARY = 8225+D("1.10")*(332_824_911*D(".006885231")
                         +27_564_743*D(".012741798")+3*TERMINAL_SECONDS)
SLOW = 8225+D("1.10")*(332_824_911*D(".043646665")+3*TERMINAL_SECONDS)


def trace_pair(left, right, failures, change, *, noncanonical=False):
    """Replay original verdicts, every prefix through the next request and paid outcomes."""
    original_faults = {"pass": 0, "early": 1, "zero": 1, "weighted": 1, "lost": 1, "altered": 2}
    faults = diagnoses = 0
    used = [0, 0]

    def original(i, start):
        nonlocal faults, diagnoses
        if i == 0:
            faults += original_faults[left]
            if left == "zero":
                return Seen(start, 0, True, True)
            end = 3 if left in ("altered", "lost") else 2
            return Seen(start, end, left != "early", left not in ("weighted", "altered"))
        faults += int(right != "pass")
        if left not in ("early", "zero") and right in ("early", "zero"):
            diagnoses += 1  # Local or nonzero failure bypasses the combined check.
        if right == "zero":
            return Seen(start, 0, True, True)
        return Seen(start, 5, right != "early", right != "weighted")

    def merged(a, b):
        nonlocal diagnoses
        accepted = a.passed and b.passed and right != "joint"
        if not accepted:
            diagnoses += 1
        return accepted

    def fresh(i, start):
        nonlocal faults
        # Include the requested ticket before looking at the next paid label.
        used[i] += 1
        if sum(used) > faults:
            raise ArithmeticError("unfunded request", i, tuple(used), faults)
        if used[i] <= failures[i]:
            faults += 1
            return Seen(start, 0, False, False)
        if i == 0:
            faults += int(change and not noncanonical)
            # Negative control uses two raw encodings of the same residue modulo 7.
            repaired = 9 if noncanonical else 4
            return Seen(start, repaired if change else 2, True, True)
        return Seen(start, 5, True, True)

    result = paired(1, original, merged, fresh)
    assert diagnoses <= 1 and diagnoses <= faults
    assert max(used) <= PAID
    assert (result is None) == any(used[i] == failures[i] == PAID for i in (0, 1))
    return used, result


def controller_checks():
    histories = quarantines = invalidations = retained = 0
    for left, right in product(("pass", "early", "zero", "weighted", "lost", "altered"),
                               ("pass", "early", "zero", "weighted", "joint")):
        if left == "altered" and right != "pass":
            continue  # Three original faults enter the marked reserve.
        if left in ("early", "zero") and right == "joint":
            continue  # No combined comparison after fallback.
        for a, b, change in product(range(PAID+1), range(PAID+1), (False, True)):
            used, result = trace_pair(left, right, (a, b), change)
            histories += 1
            quarantines += int(result is None)
            if left == "weighted" and right == "pass" and a < PAID:
                assert bool(used[1]) == change
                invalidations += int(change)
                retained += int(not change)
    assert quarantines and invalidations and retained
    try:
        trace_pair("weighted", "pass", (0, 0), True, noncanonical=True)
    except ArithmeticError as exc:
        assert exc.args == ("unfunded request", 1, (1, 1), 1)
    else:
        raise AssertionError("missed equal-residue counterexample")
    print("Paired schedules, quarantines, invalidated, retained", histories, quarantines,
          invalidations, retained)


def attempts(records):
    """Decode raw terminal copies before charging the ordinary retry controller."""
    for record in records:
        if isinstance(record, str):
            assert record in ("pass", "retry")
            yield record
            continue
        first, second, third = record
        if first != second or first != third:
            yield "retry"
            continue
        sign, sides = first
        yield "positive" if sign and all(sides) else "negative"


def screen(flags, confirm, slots):
    """Stop on victory, exhaustion of the flag pool or a failed last full check."""
    promoted = 0
    for index, outcomes in enumerate(flags, 1):
        if index > slots+1:
            return "flag cap"
        if repeat(attempts(outcomes)) == "negative":
            continue
        promoted += 1
        if confirm(index):
            return "winner"
        if promoted == PROMOTIONS+1:
            return "adjudication cap"
    return "unresolved"


def flag_checks():
    positive = (True, (True,)*5)
    failed_side = (True, (False,)+(True,)*4)
    disagreement = (positive, failed_side, failed_side)
    negative = (failed_side,)*3

    def run(outcome):
        if outcome == "inconclusive":
            return ["retry"]*(PAID+1)
        copies = (positive,)*3 if outcome == "positive" else negative
        return ["pass"]*317+[copies]

    checked = 0
    for length in range(1, 6):
        for outcomes in product(OUTCOMES, repeat=length):
            flags = [run(o) for o in outcomes]
            eligible = [i for i, o in enumerate(outcomes, 1) if o != "negative"]
            for winner in range(length+1):
                if winner in eligible[:PROMOTIONS+1]:
                    expected = "winner"
                elif len(eligible) > PROMOTIONS:
                    expected = "adjudication cap"
                else:
                    expected = "unresolved"
                assert screen(flags, lambda i: i == winner, SLOTS) == expected
                checked += 1

    for slots in (SLOTS, 166):
        earlier = [run("inconclusive")]*PROMOTIONS+[run("negative")]*(slots-PROMOTIONS)
        for answer in (run("positive"), ["retry"]*9):
            assert screen(earlier+[answer], lambda i: i == slots+1, slots) == "winner"
            assert screen(earlier+[answer], lambda _: False, slots) == "adjudication cap"
        assert screen(earlier+[run("negative")], lambda _: False, slots) == "unresolved"
        assert screen(earlier+[run("negative")]*2, lambda _: False, slots) == "flag cap"
    for extra in (4, 5):
        records = (["retry"]*8+["pass"])*2+["retry"]*extra+["pass"]*315+[negative]
        assert repeat(attempts(records)) == ("negative" if extra == 4 else "inconclusive")
    # A disagreement consumes a retry even when two copies indicate a failed side.
    # Count promotions after a later unanimous negative, or after exhausting a cap.
    assert list(attempts([disagreement, negative])) == ["retry", "negative"]
    cases = ((0, 1, 0), (0, 8, 0), (0, 9, 1), (19, 1, 0), (20, 1, 1))
    for earlier, splits, promotions in cases:
        prefix = (["retry", "pass"]*earlier)+["pass"]*(317-earlier)
        records = prefix+[disagreement]*splits+[negative]
        confirmations = []
        assert screen([records], confirmations.append, SLOTS) == "unresolved"
        assert len(confirmations) == promotions
    print("Short flag histories including possible target positions", checked)
    print("Terminal disagreement and cap checks", len(cases))


def tail(trials, probability, first):
    """Compare the finite i.i.d. dominating labels with their exponential upper bound."""
    bound = exponent(trials*probability, first)
    exact = sum(comb(trials, i)*probability**i*(1-probability)**(trials-i)
                for i in range(first, trials+1))
    assert exact <= (-bound).exp()
    return bound


def repeat_bound():
    hazards = []
    for severity in (1, 2):
        u, q, _, _ = parameters(severity, STRESS)
        attempts = 318+RETRIES
        denial = (-tail(attempts, u, RETRIES+1)).exp()
        hazards.append(attempts*q+318*u**PAID+denial)
    b = max(hazards)
    print("Repeat hazards by severity", *(float(x) for x in hazards))
    for slots in (SLOTS, 166):
        z = tail(slots+1, b, PROMOTIONS+1)
        assert z >= RISK_EXPONENT > exponent((slots+1)*b, PROMOTIONS)
        print("Slots, third and fourth promotion exponents", slots,
              round(exponent((slots+1)*b, PROMOTIONS), 9), round(z, 9))
    return b


def intensity(severity, inflation):
    pool = blocks.RECOVERY.pool
    law = pool.ONE if severity == 1 else pool.TWO
    return law*blocks.depth.GRID.INFLATION*inflation


def reserve(jobs, inflation, slots):
    marked = 32*slots
    tickets = marked
    while True:
        labels = 318*jobs+tickets
        needed = max(d*allowance(labels*intensity(d, inflation)) for d in (1, 2))
        if marked+needed <= tickets:
            break
        tickets = marked+needed
    for d in (1, 2):
        first = (tickets-marked)//d+1
        mean = labels*intensity(d, inflation)
        checks = (exponent(mean, first), *cap_exponents(jobs, tickets, d, inflation, slots))
        assert min(checks) >= RISK_EXPONENT
        print("Severity, mean, ticket/overload/penultimate/terminal exponents", d, round(mean, 4),
              *(round(x, 6) for x in checks))
    return tickets


def matched(density, inflation, loss):
    baseline = CASES[density][0]
    target = original_target(density)
    p = blocks.depth.GRID.PROBABILITY*density*blocks.depth.depth(WINDOWS)

    def delivery(jobs):
        margin = blocks.MARGIN-(jobs-baseline)
        missed = blocks.loss(baseline)*(D(blocks.MARGIN)/margin)**3
        gross = (1-missed/jobs)*(1-(1-p)**jobs)
        danger = max(risk(jobs, d, inflation) for d in (1, 2))
        debit = blocks.depth.GRID.DEBIT+D(3)/((WINDOWS << 22)-1)
        assert score(jobs, density, inflation) == gross*(1-danger)-debit
        return gross*(1-danger-loss)-debit

    lo, hi = baseline, baseline+1000
    assert delivery(lo) < target <= delivery(hi)
    while hi-lo > 1:
        middle = (hi+lo)//2
        if delivery(middle) < target:
            lo = middle
        else:
            hi = middle
    prior, current = delivery(lo), delivery(hi)
    assert prior < target <= current
    print("One fewer, target, funded", prior, target, current)
    return hi, current


def tariff(density, jobs, tickets, chance, work):
    """Bound the repeated-peak branch above the distinct branch's raw work."""
    baseline = CASES[density][0]
    rows = limits(baseline)
    count, end = rows[-1]
    rows[-1] = (count+jobs-baseline, end)
    last = 0
    for count, stop in rows:
        assert stop-count >= last
        last = stop
    spread = max(n for n, _ in rows)*(MAXIMUM_MS-MINIMUM_MS)
    values = costs(density, WINDOWS, jobs, tickets, chance, (work+spread, work), True)
    assert values == costs(density, WINDOWS, jobs, tickets, chance, (work, work), True)
    return values


def marginal(jobs, tickets, delta_jobs, delta_tickets, work_increase, slots):
    """Independent differences in seconds using the integration fee schedule."""
    cut = (D("5.451383687508")-D("5.386190571241010"))*312_013_152
    cut += (D("5.423939039535")-D("5.350468649519841"))*1_048_234
    work = (work_increase-cut*delta_jobs)/1000
    work += D("1.05")*delta_tickets*1048576*D(".005451383687508")
    span = D(".1602131")+D(".005")*1367
    primary = D("51860.75775871159813891905")+318*span+D("1.160119797")+D(".002")*13959
    retry = D("4708.2392289995")+D("1.05")*(span+D("1.160119797")+D(".002")*683)
    scan = 2230*D(".006885231")-3*D(".011020750")
    fixed = (scan-1-16*D(".011020750"))*149*jobs-60*tickets
    fixed += 76*ORDINARY-(slots+1)*2_400_000-2*86400
    fixed -= delta_jobs*primary+delta_tickets*retry
    return tuple((fixed-factor*work)/31557600 for factor in (1, STRESS))


def compare(density, inflation, slots, b):
    print("Density, inflation, slots", density, inflation, slots)
    n, g = CASES[density][:2]
    target = original_target(density)
    row = next(line for line in BILLS if line[0] == n)
    assert row[1] == g
    original = tariff(density, n, g, target, D(row[4]))
    expected = REFERENCE[density]
    assert round(original[0], -expected.as_tuple().exponent) == expected
    padding = (-D(RISK_EXPONENT)).exp()
    jobs, chance = matched(density, inflation, b+padding)
    tickets = reserve(jobs, inflation, slots)
    prior = crossing(density, target, inflation, slots)
    assert prior.score-b*b-padding >= target
    assert jobs >= prior.jobs >= row[2]
    if inflation == 1:
        assert (prior.jobs, prior.tickets) == row[2:4]
    # The previous two-repeat price is a lower bound when its extra work is unknown.
    old_work = D(row[5])+(prior.jobs-row[2])*MINIMUM_MS
    old = tariff(density, prior.jobs, prior.tickets, prior.score, old_work)
    gain, staging, diagnostics, _, day = adjustments(prior.jobs, prior.tickets, 41)
    if inflation == 1:
        direct_credit = (gain-staging-diagnostics-day-238*D("2915382.957012"))/YEAR
        for i in (0, 2):
            assert round(original[i]-old[i]+direct_credit, 8) == D(row[6+i//2])
    old_credit = (gain-staging-diagnostics-2*day-2*(slots+1-32)*SECONDS)/YEAR
    double = tuple(x-old_credit for x in old)
    work = D(row[5])+(jobs-row[2])*MAXIMUM_MS
    expanded = tariff(density, jobs, tickets, chance, work)
    gross, control, diagnoses, _, day = adjustments(jobs, tickets, 41)
    freed = (164-RETAINED)*ORDINARY
    screens = (slots+1)*SECONDS
    credit = (gross-control-diagnoses-2*day+freed-screens)/YEAR
    proposal = tuple(x-credit for x in expanded)
    saved = tuple(x-y for x, y in zip(original, proposal, strict=True))
    improved = tuple(x-y for x, y in zip(double, proposal, strict=True))
    check = marginal(jobs, tickets, jobs-n, tickets-g, work-D(row[4]), slots)
    assert min(saved) > 0 and min(improved) > 0
    for i, delta in enumerate(saved):
        assert abs(delta-check[i//2]) < D("1e-48")
    extra = (164-RETAINED)*(SLOW-ORDINARY)/YEAR
    print("Jobs, grants, earlier pair jobs, earlier grants", jobs, tickets, prior.jobs, prior.tickets)
    print("Gross, control, diagnoses, days, freed, screens, resizing in years",
          *(round(x/YEAR, 9) for x in (gross, control, diagnoses, 2*day, freed, screens)),
          round(expanded[0]-original[0], 9))
    for name, values in (("Base", original), ("New ceiling", proposal), ("Saved", saved),
                         ("Improvement vs two repeats", improved),
                         ("Saved with slow ordinary verifier", [x+extra for x in saved])):
        print(name, *(round(x, 9) for x in values))
    print("Percent, speedup, additional seconds per pair to tie at slower primary rate",
          round(100*saved[0]/original[0], 9), round(original[0]/proposal[0], 10),
          round(saved[2]*YEAR/(PAIRS*jobs), 9))


def main():
    fixed = 7200+100*YEAR+41*(3045904+3*TERMINAL_SECONDS)+164*ORDINARY
    fixed += blocks.parity.PREMIUM*12_000*3*TERMINAL_SECONDS
    assert fixed == FEES[2]
    print("Ordinary and slower independent replay seconds", ORDINARY, SLOW)
    controller_checks()
    flag_checks()
    seconds_bound()
    b = repeat_bound()
    for density in CASES:
        compare(density, D(1), SLOTS, b)
        compare(density, STRESS, 166 if density == D(".95") else SLOTS, b)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable controller and tariff checks")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        main()
