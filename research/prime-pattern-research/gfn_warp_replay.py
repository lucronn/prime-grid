"""Verify warp-exchange manifests, free T4 receipts, timing and cost gates."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
import importlib.util
from io import StringIO
import json
from pathlib import Path

from gfn_pair_replay import KERNELS
from gfn_warp_scalar_t4 import configuration as scalar_configuration
from gfn_warp_t4 import configuration


MANIFESTS = {
    "four": {"74f4b3644bb0119246e3002f77bd702699bc1f55450ac680857e87ae2320a4f2"},
    "one": {"5e8108fbd1adf88f481fb23c0b052d9558b67ab82d842e745daaaa7621bf2bb4"},
}


SCALAR_MANIFESTS = {
    "four": {"29555751a3628509dbe37a7f11a773f15a0a70f653c35e1eb87265d1997dc50e"},
    "one": {"5564c0162e1b289331b28e7b9f14ab1f6de9280fbef9c194cc7f0b2c000a8dd2"},
}


def manifest(point, scalar=False):
    """Rebuild every transmitted source, including generated headers and schedules."""
    trial = scalar_configuration(point) if scalar else configuration(point)
    return source_manifest(trial)


def source_manifest(trial):
    files = trial.payload()
    hashes = {name: sha256(text.encode()).hexdigest() for name, text in files.items()}
    return hashes, sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest()


def receipt_parser(driver, manifests):
    """Bind the common receipt, resource and schedule checks to one warp trial."""
    path = Path(__file__).with_name("gfn_inverse_replay.py")
    spec = importlib.util.spec_from_file_location("warp_receipts", path)
    parser = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(parser)
    parser.configuration = driver
    parser.MANIFESTS = manifests
    parser.KERNELS = KERNELS + tuple(
        (threads, kib, prefix.replace("6detail", "11warp_detail"))
        for threads, kib, prefix in KERNELS[:3]
    )
    read_schedule = parser.check_sources

    def check_sources(point, files, recorded):
        expected, digest = source_manifest(driver(point))
        if recorded != expected:
            raise ValueError("archived warp sources differ from the active driver")
        print("Source files and SHA256", len(expected), digest)
        return read_schedule(point, files, recorded)

    parser.check_sources = check_sources
    return parser


def parser_for_warp(scalar=False):
    """Use the checked six-order parser without mutating the archived inverse verifier."""
    if scalar:
        parser = receipt_parser(scalar_configuration, SCALAR_MANIFESTS)
    else:
        parser = receipt_parser(configuration, MANIFESTS)
    read_rows = parser.measurements

    def measurements(point, report, bits):
        trial = parser.configuration(point)
        lines = report["trial"].splitlines()
        if report["calibration"] != trial.name or not lines or lines[-1] != trial.success:
            raise ValueError("incorrect warp header or completion marker")
        # Only the trial name and completion marker differ in the timing format.
        lines[-1] = "PASS INVERSE"
        timing = dict(report, calibration="gfn-inverse-"+point, trial="\n".join(lines))
        return read_rows(point, timing, bits)

    parser.measurements = measurements
    return parser


parser = parser_for_warp()


def evaluate(result):
    """Require all earlier timing and resource tests plus 1% on each charged comparison."""
    log = StringIO()
    with redirect_stdout(log):
        passed = parser.evaluate(result)
    print(log.getvalue().replace("Scaled before", "Warp before"), end="")
    raw = parser.totals(result.slices)
    common = 3*(max(map(max, result.draw.values())) + max(map(max, result.export.values())))
    actual = [sum(result.draw[i][arm]+result.export[i, last][arm]
                  for i, last in enumerate((3, 3, 7))) for arm in (1, 2)]
    passed &= 100*(raw[2]+actual[1]) <= 99*(raw[1]+actual[0])
    passed &= 100*(raw[2]+common) <= 99*(raw[1]+common)
    print("Passed including both 1% gates", passed)
    # Keep correlated slices together when omitting a timing block.
    blocks = [parser.totals(result.slices[i:i+6]) for i in range(0, len(result.slices), 6)]
    for control in (0, 1):
        omission = [100*(1-(raw[2]-row[2])/(raw[control]-row[control])) for row in blocks]
        print("Control, blocks won, leave-one-out arithmetic savings %", control,
              sum(row[2] < row[control] for row in blocks),
              round(min(omission), 6), round(max(omission), 6))
    return passed


def interval_rates(rows):
    blocks = [parser.mean_rates([s for s in rows if s.block == index])
              for index in sorted({s.block for s in rows})]
    assert len(blocks) == 4
    return parser.mean_rates(rows), tuple(map(max, zip(*blocks, strict=True)))


def calibrated_rates(results, repeats=()):
    """Apply both controls' worst interval mean and block-peak transfers per phase."""
    import gfn_inverse_price as pricing

    rates = [[], [], []]
    for phase, intervals in enumerate(((0, 2), (1,))):
        samples = []
        for result in results:
            for interval in intervals:
                rows = [s for s in result.slices if s.interval == interval]
                samples.extend(interval_rates(rows))
        for result in repeats:
            for start in (4, 8):
                rows = [s for s in result.slices if s.interval == phase and start <= s.block < start+4]
                samples.extend(interval_rates(rows))
        for arm, prior in enumerate((pricing.ORIGINAL, pricing.ROUNDED)):
            rates[arm].append(max(prior[phase], max(row[arm] for row in samples)))
        transferred = max(rates[arm][phase]*row[2]/row[arm] for arm in (0, 1) for row in samples)
        rates[2].append(max(transferred, max(row[2] for row in samples)))

    trials = [*results, *repeats]
    draw = max(pricing.DRAW_MS, *(max(map(max, r.draw.values())) for r in trials))
    export = max(pricing.EXPORT_MS, *(max(map(max, r.export.values())) for r in trials))
    return rates, draw, export


def price(results):
    import gfn_inverse_price as pricing

    rates, draw, export = calibrated_rates(results)
    pricing.compare(*rates, draw, export)
    passed = True
    for case in pricing.campaigns():
        costs = [case.price(*rate, draw, export).total for rate in rates]
        published = case.price(*pricing.ORIGINAL).total
        passed &= costs[2] < min(published, *costs[:2])
        gap = published-costs[2]
        phase_cost = case.price(*rates[2], draw, export).phases
        print("Density, projected years and % saved from published, break-even phase slowdown %",
              case.density, round(gap, 6), round(100*gap/published, 6), round(100*gap/phase_cost, 6))
    print("Passed cost gates at both densities", passed)
    return passed


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("point", choices=MANIFESTS)
    cli.add_argument("attempt")
    cli.add_argument("--scalar", action="store_true", help="verify the named-register follow-up")
    cli.add_argument("--replication", help="second shift-one receipt after a shift-four pass")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    if args.scalar:
        parser = parser_for_warp(scalar=True)
    with localcontext() as context:
        context.prec = 60
        first = parser.replay(args.point, args.attempt)
        passed = evaluate(first)
        if args.replication:
            if not passed or args.point != "four":
                raise ValueError("replication requires a successful shift-four run")
            second = parser.replay("one", args.replication)
            if evaluate(second):
                price([first, second])
