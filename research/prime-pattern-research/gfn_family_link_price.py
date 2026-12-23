"""Reprice local conversions and comparisons against the archived shared T4 trial.

These are conditional sensitivities. The maximum complete weighted scan is
charged separately. Primary arithmetic, terminal copies, independent replay
and delivery assumptions use the historical campaign tariffs.
"""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import dataclass
from fractions import Fraction as F
from math import ceil, floor

import gfn_family_shared_device_price as device
import gfn_family_shared_sensitivity as prior
from gfn_family_shared_device_price import GROUPED_GRANTS, GROUPS, NS, ROUNDING, YEAR


ATTEMPT = "84de8c3e45d04fbe9020f0b23b34f6e8"
REPORT = "2f9a27158fe8cade74617ed18314bc226eedd1a21820bfb8d37b647e03166392"
REPEAT_LIMIT = 2_400_000 * NS
TEN_MS = 10_000_000


def archived():
    """Read the pinned report through the closed-budget, manifest and receipt audit."""
    from gfn_family_shared_t4 import Trial, verify
    from gfn_t4 import supervisor
    from mersenne_guarded_replay import RACE

    if not __debug__:
        raise RuntimeError("Enable receipt and price checks")
    runner = supervisor(Trial)
    folder = runner.latest(RACE / ("cuda-" + Trial.name), ATTEMPT)
    if runner.digest(folder / "report.json") != REPORT:
        raise RuntimeError("Archived T4 report changed")
    with redirect_stdout(None):
        return verify(ATTEMPT)


@dataclass(frozen=True)
class LocalRates(prior.Rates):
    convert: int
    compare: int

    def __post_init__(self):
        if not all(map(device.valid, (self.square, self.product, self.convert, self.compare))):
            raise ValueError("Operation costs must be positive integer nanoseconds")

    def link_delta(self, exports):
        return exports * (self.convert - prior.CONVERT) + 3 * (self.compare - prior.COMPARE)

    def loaded(self, plan):
        return super().loaded(plan) + self.link_delta(plan.exports)

    def cap(self, length):
        exports = (length - 1) // prior.fees.PLAIN + 2
        return super().cap(length) + self.link_delta(exports)

    def initial(self):
        span = max(self.loaded(prior.BASE), self.loaded(prior.PLAIN))
        return 1000 * ceil(F(316 * span + 2 * self.cap(prior.SPAN), 1000))

    def votes(self, precheck=False):
        work = 15 * self.product + 10 * self.convert + (5 + precheck) * self.compare
        return max(1, ceil(F(work, NS)))

    def diagnosis(self, extra_checks=False):
        work = 3500 * self.square + 61 * self.product + extra_checks * self.compare
        return max(120, 20 + ceil(F(4 * work, NS)))


def price(rates, scan_ns):
    """Charge the local prices on both plans and retain the full final scan excess."""
    if not __debug__:
        raise RuntimeError("Enable price checks")
    if not device.valid(scan_ns):
        raise ValueError("Expected positive integer nanoseconds per complete scan")
    changes = [new - old for new, old in zip(rates.classes(), device.OLD_PRICES, strict=True)]
    individual, extra, grouped = device.planned_changes(changes)
    retry = rates.retry() - device.OLD_RETRY
    premium = prior.PREMIUM * retry
    repeat = prior.REPEAT + rates.initial() - prior.OLD.initial() + 21 * retry
    diagnosis, votes = rates.diagnosis(), rates.votes()
    reserve = GROUPED_GRANTS * (diagnosis + votes - 121) * NS
    reserve += prior.REPEATS * max(0, repeat - REPEAT_LIMIT)

    # The grouped schedule replaces four 663-export mixed spans with four
    # 340-export prefixes. The three local comparisons on each side cancel.
    credit = device.direct(rates.square, rates.product)[1]
    credit += 4 * (prior.BASE.exports - 340) * (rates.convert - prior.CONVERT)
    excess = max(0, scan_ns - 3534 * rates.square - 78 * rates.product)
    group_fee = reserve + GROUPS * (excess - (credit - device.OLD_CREDIT))
    control_fee = device.INDIVIDUAL_GRANTS * premium
    grouped_fee = GROUPED_GRANTS * premium + group_fee

    def interval(base, change, fee, rounding):
        low, high = change
        return base + (low + fee) / YEAR - rounding, base + (high + fee) / YEAR + rounding

    control = interval(device.BOOKED, individual, control_fee, ROUNDING)
    four = interval(device.BOOKED - device.RELEASE, grouped, grouped_fee, 2 * ROUNDING)
    matched = interval(device.RELEASE, (-extra[1], -extra[0]), control_fee - grouped_fee, ROUNDING)
    historical = device.BOOKED - four[1], device.BOOKED - four[0]
    return device.Bill(rates.square, rates.product, control, four, matched, historical,
                       diagnosis, votes, repeat)


def crossings(square, product, compare, scan_ns):
    """Last guaranteed saving and first non-saving vs the historical individual budget."""
    def boundary(side):
        def saving(convert):
            rates = LocalRates(square, product, convert, compare)
            return price(rates, scan_ns).absolute[side]

        # Removing 74*4*323 exports per job leaves positive counts in
        # every class. All recovery charges are nondecreasing.
        low, high = 0, TEN_MS
        while saving(high) > 0:
            high *= 2
        while high - low > 1:
            mid = (low + high) // 2
            if saving(mid) > 0:
                low = mid
            else:
                high = mid
        assert (low == 0 or saving(low) > 0) and saving(high) <= 0
        return low, high

    return boundary(0)[0] or None, boundary(1)[1]


def report(rates, scan_ns):
    bill = price(rates, scan_ns)
    print("Local conversion and comparison ns", rates.convert, rates.compare)
    print("  Individual and grouped T4-years", device.interval(bill.individual),
          device.interval(bill.grouped))
    print("  Matched and historical savings T4-years", device.interval(bill.matched),
          device.interval(bill.absolute))
    percent = min(100 * bill.matched[0] / x for x in bill.individual)
    ratio = min(1 + bill.matched[0] / x for x in bill.grouped)
    print("  Matched minimum percent and speedup",
          floor(percent * 10**6) / 10**6, floor(ratio * 10**6) / 10**6)
    print("  Retry and initial ns", rates.retry(), rates.initial())
    print("  Diagnosis, vote and repeat seconds", bill.diagnosis_seconds,
          bill.vote_seconds, bill.repeat_ns / NS)
    print("  Total repeat overage ns", prior.REPEATS * max(0, bill.repeat_ns - REPEAT_LIMIT))
    extra_diag = rates.diagnosis(extra_checks=True) - bill.diagnosis_seconds
    extra_vote = rates.votes(precheck=True) - bill.vote_seconds
    print("  Separate T4-year debits for four diagnosis checks and one vote precheck",
          *(round(delta * GROUPED_GRANTS * NS / YEAR, 6) for delta in (extra_diag, extra_vote)))
    print("  Remaining seconds per group for both lower savings",
          floor(bill.margin_ns / 1000) / 10**6)


def replay(samples, scans, convert=None, compare=None):
    """Use the two verified block summaries and the slower complete scan."""
    if not isinstance(scans, dict) or set(scans) != {484, 538}:
        raise ValueError("Supply both public scan pairs")
    for arithmetic, complete in scans.values():
        if not (device.valid(arithmetic) and device.valid(complete) and arithmetic < complete):
            raise ValueError("Expected increasing positive integer scan durations in ns")
    scan_ns = max(complete for _, complete in scans.values())
    endpoint = max(complete - arithmetic for arithmetic, complete in scans.values())
    print("Maximum complete scan and maximum endpoint including download ns", scan_ns, endpoint)
    if convert is None and compare is None:
        scenarios = [(prior.CONVERT, prior.COMPARE), (prior.CONVERT, endpoint),
                     (TEN_MS, endpoint), (TEN_MS, TEN_MS)]
    else:
        scenarios = [(prior.CONVERT if convert is None else convert,
                      endpoint if compare is None else compare)]
    for mode, basis in device.summarize(samples).items():
        square, product = basis.square_ns, basis.product_ns
        excess, debit, _ = device.scan_cost(basis, scan_ns)
        print(mode, "square and product ns", square, product)
        print("Full scan excess ns per group and debit T4-years", excess, round(float(debit), 6))
        original = price(LocalRates(square, product, prior.CONVERT, prior.COMPARE), scan_ns)
        assert original.individual == basis.individual
        assert original.grouped == tuple(value + debit for value in basis.grouped)
        assert original.matched == tuple(value - debit for value in basis.matched)
        assert original.absolute == tuple(value - debit for value in basis.absolute)
        for conversion, comparison in scenarios:
            report(LocalRates(square, product, conversion, comparison), scan_ns)
        for comparison in dict.fromkeys(e for _, e in scenarios):
            last, first = crossings(square, product, comparison, scan_ns)
            print("Comparison ns, conversion ns last positive lower historical saving",
                  "and first nonpositive upper saving", comparison, last, first)


def main():
    parser = ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--conversion-ns", "--convert-ns", type=int,
                        help="local conversion cost, default historical rate for a custom comparison")
    parser.add_argument("--comparison-ns", "--compare-ns", type=int,
                        help="local comparison cost, default slow endpoint for a custom conversion")
    args = parser.parse_args()
    if any(value is not None and not device.valid(value) for value in vars(args).values()):
        parser.error("Operation costs must be positive integer nanoseconds")
    samples, scans = archived()
    print("Verified T4 attempt and report SHA256", ATTEMPT, REPORT)
    print("Conditional local verifier sensitivities. Independent replay uses its booked rate.")
    replay(samples, scans, args.conversion_ns, args.comparison_ns)


if __name__ == "__main__":
    main()
