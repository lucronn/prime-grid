"""Independent, exact nominal T4-year accounting from one or two timing reports.

The 82.6875-bit plan is fixed. Supply released reports after the native and
arithmetic checks. This audit consumes their timing data only, using the
published 42-bit sums without rereading the candidate inventory.
"""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from gfn_family_column_connected_recount import (
    MS, ORDERS, REVERSED, STEPS, measurements, recount, require,
)


# gfn_discovery_fingerprint.md, Independent cost difference. Units are 10^-12 ms.
REPEATED = 2_936_479_028_753_713_444_352_373
DISTINCT = 2_886_185_164_422_078_216_563_373
JOBS, GRANTS = 1_582_313, 3_152_037
RETRIES = F(21, 20)*GRANTS
YEAR_MS = 31_557_600_000
SPAN = 1 << 20
MIXED = 298*((SPAN-1)//1584)*1584
PLAIN = ((SPAN-1)//1537)*1537
DRAWS = (SPAN-1)//1537+1

# gfn_discovery_ordinary_stress.py and gfn_discovery_height_blocks.py, ms.
ORIGINAL = F("5.451383687508")
K = F("5.386190571241010")
TARIFF = tuple(map(F, ("160.119797", "8.930090", "11.726976", "27.140806")))
# gfn_discovery_parity_rates.py charges 1 s per setup and 2 ms per exit.
EXITS = (298+20*DRAWS+1)*JOBS + DRAWS*RETRIES
INTEGRATION = 1000*(JOBS+RETRIES) + 2*EXITS


def fixed_ms():
    """Screen charges and the frozen proof/retry fees in gfn_discovery_signed_middle_price.py."""
    # 5,350 keys through the early screen. Late windows carry two 25% reserves.
    late = 442_688_211_600-(1 << 26)
    early = F("58.675")*YEAR_MS*F(5350, 5300)*F(5, 4)
    screen = late*F("70.374079")*F(25, 16) + ((late+63)//64)*F("353.919623")
    # Three preparation days, sorting, two samples and late preparation.
    # The calibrated fee per grant already covers its retry premium.
    fees = 7*86400 + F("3759658051.256559642")
    fees += JOBS*F("51860.75775871159813891905") + GRANTS*F("4708.2392289995")
    return early + screen + 1000*fees


def bills(rate, peaks):
    """Charge both possible upper sums, with the boundary cost of each."""
    setup, publication, restore, redraw = peaks
    # The 42-bit keys already include lengths above the 332M origin and
    # the original plain-rate adjustment. Reprice only guaranteed steps.
    per_primary = rate*MIXED + ORIGINAL*(332_000_000-MIXED)
    per_primary += PLAIN*(F("5.350468649519841")-F("5.423939039535"))
    base = fixed_ms() + JOBS*(per_primary+setup) + RETRIES*(SPAN*ORIGINAL+setup)
    spans = 318*JOBS+RETRIES

    # gfn_discovery_boundary_receipt.py reserves cover excess over publication
    # and redraw fees. Each span has one more publication than redraws.
    def boundary(reserve):
        output = max(reserve, publication-F("7.853344"))
        refresh = max(reserve, redraw-F("23.203218"))
        return spans*(max(restore, F("160.2131"))+output+DRAWS*(output+refresh))

    pilot = base + F(REPEATED, 10**12) + boundary(1)
    full = base + F(DISTINCT, 10**12) + boundary(5) + INTEGRATION
    # At nominal yield the larger reserve cannot cost less. Even if the two
    # reserves cancel, the exit fee exceeds the gap in the two price sums.
    require(full-pilot >= INTEGRATION-F(REPEATED-DISTINCT, 10**12) > 0,
            "nominal integration branch dominance failed")
    return pilot/YEAR_MS, full/YEAR_MS


def audit(samples):
    passed, ratios, absolute, setups, holds = zip(*samples, strict=True)
    rate = max(K*max(ratios), max(absolute))
    observations = [(setup, *charges) for setup, charges in zip(setups, holds, strict=True)]
    peaks = tuple(map(max, zip(TARIFF, *observations, strict=True)))
    old = bills(K, TARIFF)
    require(round(old[0]*10**6) == 95_357_171_823 and round(old[1]*10**10) == 954_119_912_470_822,
            "nominal historical totals changed")
    control = bills(K, peaks)
    staged = bills(rate, peaks)
    require(all(x-y == JOBS*MIXED*(K-rate)/YEAR_MS for x, y in zip(control, staged, strict=True)),
            "mixed savings imply a change in another charge")
    return all(passed), rate, peaks, old, control, staged


def show(value):
    return f"{Decimal(value.numerator)/value.denominator:.12f}"


def absolute_savings(report):
    """Smallest observed saving per step in ms for scheduled groups and single visits."""
    orders, _, visits, _, _ = measurements(report)
    all_visits = range(6)
    groups = [all_visits, range(3), range(3, 6), (0, 1), (2, 3), (4, 5)]
    for order in ("KR", "RK"):
        groups.append([i for i in all_visits if orders[i] == order])
    for omitted in all_visits:
        groups.append([i for i in all_visits if i != omitted])
    grouped, individual = [], []
    for clock in ("gpu", "host"):
        savings = [F(getattr(k, clock)-getattr(r, clock), MS*STEPS)
                   for k, r in zip(visits["K"], visits["R"], strict=True)]
        individual.extend(savings)
        grouped.extend(sum(savings[i] for i in group)/len(group) for group in groups)
    return min(grouped), min(individual)


def transfer(rate, peaks, historical, matched, reports):
    slope = F(JOBS*MIXED, YEAR_MS)
    overhead = matched-historical
    require(overhead >= 0, "negative overhead")
    differences = [absolute_savings(report) for report in reports]
    grouped, single = map(min, zip(*differences, strict=True))
    require(single <= grouped, "impossible group average")
    for label, saving in (("ratio and floor", K-rate), ("weakest group", grouped),
                          ("weakest visit", single), ("zero", F(0))):
        cost = max(bills(K-saving, peaks))
        require(cost == matched-slope*saving, "transfer discrepancy")
        print(label, "us saved per step, years, saving %",
              show(1000*saving), show(cost), show(100*(1-cost/historical)))
    print("Break-even and 1% saving, us per step",
          show(1000*overhead/slope), show(1000*(overhead+historical/100)/slope))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("reports", type=Path, nargs="+")
    paths = parser.parse_args().reports
    if len(paths) > 2:
        parser.error("Supply one report or a pair in opposite orders")
    reports, samples = {}, []
    for path in paths:
        data = path.read_bytes()
        report = json.loads(data)
        print(report["attempt"], "SHA-256", sha256(data).hexdigest())
        order = tuple(report["order"])
        name = "gfn-family-column-connected" if order == ORDERS else "gfn-family-column-confirm"
        require(report["calibration"] == name and report["method"] == "typed",
                "wrong column experiment")
        require(order not in reports, "need opposite orders")
        reports[order] = report
        with redirect_stdout(None):
            samples.append(recount(report))
    if len(samples) == 2:
        first = reports[ORDERS]["attempt"]
        second = reports[REVERSED]
        require(second["attempt"] != first and second["reference_attempt"] == first,
                "need a separate confirmation of the original")
    passed, rate, peaks, old, control, staged = audit(samples)
    print("Mixed ms/step, setup, publication, restoration, redraw ms", show(rate), *map(show, peaks))
    for name, pair in (("Historical K", old), ("Matched K", control), ("Staged S", staged)):
        print(name, "pilot and integration T4-years", *map(show, pair))
    cost = max(staged)
    for name, original in (("historical", max(old)), ("matched", max(control))):
        print("Saved vs", name, "T4-years, %, speedup", show(original-cost),
              show(100*(1-cost/original)), show(original/cost))
    print("Nominal price pass", cost < min(max(old), max(control)),
          "timing pass", passed, "opposite-order pair", len(samples) == 2)
    transfer(rate, peaks, max(old), max(control), reports.values())


if __name__ == "__main__":
    main()
