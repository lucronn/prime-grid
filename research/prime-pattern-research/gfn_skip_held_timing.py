"""Check the scaled held-tile worker against the original paired T4 intervals."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import partial
import re

import gfn_skip_interval_replay as baseline
import gfn_skip_slope_timing as timing
from gfn_warp_replay import receipt_parser


SUCCESS = "PASS SKIP HELD"


@dataclass(frozen=True)
class Run(baseline.sustained.Run):
    audit: timing.Audit


def audit(lines, *, trial_seconds=None, success=SUCCESS):
    """Check the worker marker before replaying the common 192-line format."""
    if success != SUCCESS:
        rows = lines.splitlines() if isinstance(lines, str) else list(lines)
        if not rows or rows[-1] != success:
            raise ValueError("unexpected scaled worker marker")
        rows[-1] = SUCCESS
        lines = rows
    return timing.audit(lines, held=True, trial_seconds=trial_seconds)


def read_run(point, report, bits, *, reader):
    """Parse both ways, matching the decimal replay to the compiled worker."""
    success = reader.configuration(point).success
    raw = audit(report["trial"], trial_seconds=report["trial_seconds"], success=success)
    if raw.point != point:
        raise ValueError("unexpected held trial or grid point")
    readings = {}

    def sensor(line, index, phase):
        match = re.fullmatch(rf"SENSOR {index} {phase} ([0-9]+) ([0-9]+)", line)
        if not match:
            raise ValueError("missing or malformed device reading")
        clock, temperature = map(int, match.groups())
        if not (1 <= clock <= 3000 and 0 <= temperature <= 120):
            raise ValueError("invalid device reading")
        readings[index, phase] = clock, temperature

    result = baseline.measurements(
        point, report, bits, reader=reader, damage=20, cycles=12,
        replay_slices=baseline.interval.interval, reference_blocks=4, sensor=sensor,
        full_intervals=True)
    active = baseline.resources(report, reader)
    if len(result.kernels) != 19 or active[17:19] != [2, 2]:
        raise ValueError("incomplete kernel list or insufficient held grid residency")
    if len(readings) != 24 or len(result.slices) != 24:
        raise ValueError("incomplete interval replay")
    run = Run(result, min(active[7], active[14]), min(active[5:7]+active[12:14]), readings, raw)
    for phase, stats in enumerate(raw.phases):
        rows = baseline.interval.scored(run, phase)
        if tuple((r.original, r.split) for r in rows) != stats.rows:
            raise ValueError("scored rows differ between readers")
    return run


def build_parser(configuration, manifests):
    """Bind the supervised source, allocation and release checks to this worker."""
    reader = receipt_parser(configuration, manifests)
    reader.KERNELS = tuple((threads, 7 if i in (15, 16) else kib, symbol)
                           for i, (threads, kib, symbol) in enumerate(baseline.parser.KERNELS))
    reader.measurements = partial(read_run, reader=reader)
    return reader


def rates(*runs):
    """Return the exact transfer after both timing gates, before scaled checkpoint costs."""
    if not runs or len({run.audit.point for run in runs}) != len(runs):
        raise ValueError("supply one run per grid point")
    with localcontext() as context:
        context.prec = 60
        for run in runs:
            if not run.audit.passed or not baseline.interval.evaluate(run):
                raise ValueError("held timing or resource gate failed on "+run.audit.point)
        original, revised, adverse, draw, export = baseline.interval.price_rates(runs)
        replay = (*original, *revised, *adverse, draw, export)
        transfer = timing.transfer(*(run.audit for run in runs))
        exact = (*transfer.original, *transfer.revised, *transfer.adverse,
                 transfer.draw, transfer.export)
        if transfer.bridge or any(abs(a-Fraction(b)) > Fraction("1e-45")
                                  for a, b in zip(exact, replay, strict=True)):
            raise ValueError("inconsistent held fee or transfer rates")
        return transfer


def _controls(point, folder, reader):
    import gfn_skip_interval_fixtures as fixtures

    bits = f"{fixtures.exponent_head(point):b}"
    log = None
    if folder is not None:
        root = folder/point
        trial = reader.configuration(point)
        if reader.check_sources(point, root, fixtures.sources(root, trial.files)) != bits:
            raise ValueError("held fixture schedule mismatch")
        log = (root/"full_compiler.txt").read_text()
    kernels, entries = fixtures.kernels(log, reader)
    report = fixtures.fixture(point, bits, kernels, log or "".join(entries), reader)
    prior = report["trial"]
    lines = prior.splitlines()
    bridge = [line for line in lines if line.startswith("BRIDGE ")]
    assert len(bridge) == 2
    lines = [line for line in lines if line not in bridge]
    report["trial"] = "\n".join(lines)
    report["trial_seconds"] -= sum(Decimal(line.split()[-1]) for line in bridge)/1000
    run = reader.measurements(point, report, bits)
    assert run.audit.spent == report["trial_seconds"]*1000
    assert run.audit.steps == 24968 and run.audit.wins == 16
    assert run.audit.saved_pct == Fraction(50, 3) and not run.audit.bridges
    assert rates(run).bridge == 0
    rejected = 0

    def reject(**changes):
        nonlocal rejected
        try:
            altered = reader.measurements(point, dict(report, **changes), bits)
            rates(altered)
        except ValueError:
            rejected += 1
            return
        raise AssertionError("accepted damaged held transcript")

    for i in range(len(lines)):
        reject(trial="\n".join(lines[:i]+["MALFORMED"]+lines[i+1:]))
    reject(trial=prior, trial_seconds=700)
    success = reader.configuration(point).success
    reject(trial=report["trial"].replace(success, "PASS SKIP WINGS"))
    if success != SUCCESS:
        reject(trial=report["trial"].replace(success, SUCCESS))
    variants = ("PASS SKIP ROTOR", "PASS SKIP SIGNAL", "PASS SKIP WEAVE", "PASS SKIP DIRECT",
                "PASS SKIP BANK", "PASS SKIP COMPACT", "PASS CARRY JOIN")
    if success in variants:
        for previous in variants[:variants.index(success)]:
            reject(trial=report["trial"].replace(success, previous))
    reject(trial=report["trial"].replace("DAMAGE 20", "DAMAGE 18"))
    reject(trial=report["trial"].replace("INTERVAL 1 1584", "INTERVAL 0 1584"))
    reject(trial_seconds=report["trial_seconds"]-Decimal(".0001"))
    reject(trial_stderr="trial diagnostics")
    reject(shift=0)
    for i, entry in enumerate(entries):
        damaged = entry.replace("0 bytes spill stores", "4 bytes spill stores")
        assert damaged != entry
        reject(build_stderr=report["build_stderr"].replace(entry, damaged))
        fields = kernels[i].split()
        fields[2] = str(int(fields[2])-1)
        reject(trial=report["trial"].replace(kernels[i], " ".join(fields)))
    for i in (15, 16):
        reject(trial=report["trial"].replace(kernels[i], kernels[i].replace(" 7168 ", " 13312 ")))
    for i in (10, 11, 17, 18):
        reject(trial=report["trial"].replace(kernels[i], kernels[i][:-1]+"1"))
    for revised in ("5.9400001", "6.0000000"):
        reject(trial=report["trial"].replace("6.0000000 5.0000000", "6.0000000 "+revised),
               trial_seconds=700)
    return run, rejected


def controls(reader, folder=None):
    """Run synthetic checks with stub resources or two compiled and pinned bundles."""
    runs = []
    with localcontext() as context:
        context.prec = 60
        for point in ("one", "four"):
            with redirect_stdout(None):
                run, rejected = _controls(point, folder, reader)
            print(point, "synthetic held timing passed, rejections", rejected)
            runs.append(run)
        with redirect_stdout(None):
            assert rates(*runs).bridge == 0
    return tuple(runs)


if __name__ == "__main__":
    from gfn_skip_held_t4 import configuration

    if not __debug__:
        raise RuntimeError("enable fixture assertions")
    controls(build_parser(configuration, {}))
