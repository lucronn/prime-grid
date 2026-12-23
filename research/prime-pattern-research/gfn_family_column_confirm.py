"""Reverse every K/S visit and recheck all 18 images of the connected d=484 trial."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
import sys

import gfn_family_column_connected as first
import gfn_t4


DRIVER = Path(__file__).name
LIFT = "gfn_family_column_lift.cuh"
ORIGINAL = "19b34edeb528b91220aae65f527dc7dad55d821abd2092c45c92e7c4785029b7"
ATTEMPT = "9a92e567d4394ca3adaa5c6e79f47597"
ORDERS = tuple(order[::-1] for order in first.ORDERS)
ENDS = (28, 1612, 3196, 4780, 6364)
REFERENCE_END = 3196


def confirmation(text):
    """Recompute two intervals with ordinary arithmetic, lift all intervals independently."""
    from gfn_five_sources import _replace

    def order(values):
        return ",".join(json.dumps(value) for value in values)

    text = _replace(text, "gfn_family_column_digest.cuh", LIFT)
    text = _replace(text, order(first.ORDERS), order(ORDERS))
    text = _replace(text, "    U* image[intervals+1] = {};", """    static constexpr int blocks = 2;
    static_assert(warm+blocks*mixed==3196);
    U* image[blocks+1] = {};""")
    text = _replace(text, "i<=intervals", "i<=blocks")
    start = text.index("            const U* expected = reference.image[step];")
    end = text.index('            std::printf("VERIFIED %d', start)
    text = text[:start]+"""            if (step<=Reference::blocks) {
                const U* expected = reference.image[step];
                ordinary_check::compare_image(live[r].image,live[r].bits,expected);
                ordinary_check::compare_image(cold[r].image,cold[r].bits,expected);
            }
"""+text[end:]
    text = _replace(text, 'std::printf("VERIFIED %d %d LIVE+COLD %d %d\\n",r,',
                    'std::printf("%s %d %d LIVE+COLD %d %d\\n",'
                    'step<=Reference::blocks ? "VERIFIED" : "PAIRED",r,')
    start = text.index("    column_cache::record(warm,")
    end = text.index("    check(cudaFree(k));",start)
    text = text[:start]+"""    for (int i=0; i<2; ++i)
        column_lift::record(warm,start[i],start_bits[i]);
    for (int i=0; i<groups; ++i) {
        const int step = warm+(1+i/2)*mixed;
        const auto& live = comparison.live[i];
        const auto& cold = comparison.cold[i];
        column_lift::record(step,live.image,live.bits);
        column_lift::record(step,cold.image,cold.bits);
    }
"""+text[end:]
    return _replace(text, first.Trial.success, Trial.success)


class Trial(first.Trial):
    name = "gfn-family-column-confirm"
    identity = dict(first.Trial.identity, calibration=name, order=list(ORDERS),
                    reference_end=REFERENCE_END, reference_attempt=ATTEMPT)
    driver = DRIVER
    files = (*first.Trial.files, DRIVER, LIFT)
    success = "PASS COLUMN CONFIRM"
    window = 510

    @staticmethod
    def payload():
        from gfn_discovery_match_t4 import manifest, PREPARE
        from gfn_five_sources import _replace

        data = first.Trial.payload()
        gfn_t4.require(manifest(data)==ORIGINAL, "connected source drift")
        for name in (DRIVER, LIFT):
            data[name] = (gfn_t4.DIR/name).read_text()
        data[PREPARE] = _replace(data[PREPARE], "20261221951ULL", "20261222741ULL")
        unit = first.parent.UNIT
        data[unit] = confirmation(data[unit])
        return data


def preflight(data):
    from subprocess import run
    from tempfile import TemporaryDirectory

    first.preflight(data)
    with TemporaryDirectory() as tmp:
        for name, body in data.items():
            if name.endswith(".py"):
                (Path(tmp)/name).write_text(body)
        worker = f"""from gfn_family_column_confirm import Trial
assert Trial.files == {Trial.files!r} and Trial.identity == {Trial.identity!r}
assert Trial.driver == {DRIVER!r} and Trial.window == {Trial.window}
assert Trial.build("g++-13",True) == {Trial.build("g++-13",True)!r}
assert Trial.build("g++",False) == {Trial.build("g++",False)!r}
"""
        run([sys.executable,"-B","-E","-S","-c",worker],cwd=tmp,check=True,timeout=16)


def compare_audits(report, scored):
    from decimal import Decimal, localcontext
    from gfn_family_column_connected_recount import recount

    def decimal(q):
        return Decimal(q.numerator)/q.denominator

    with redirect_stdout(None), localcontext() as context:
        context.prec = 60
        passed, ratio, peak, setup, fees = recount(report)
        assert scored == (passed, decimal(ratio), decimal(peak), decimal(setup),
                          tuple(map(decimal, fees))), "timing recount disagrees"


def read_original():
    """Only the independently verified first receipt can supply the canonical digests."""
    from gfn_family_column_price import evaluate
    from mersenne_guarded_replay import RACE

    with redirect_stdout(None):
        timing, costs = first.verify(ATTEMPT)
        assert timing and evaluate(*costs), "first trial failed"
    directory = gfn_t4.supervisor(first.Trial).latest(RACE/("cuda-"+first.Trial.name),ATTEMPT)
    original = json.loads((directory/"report.json").read_bytes())
    compare_audits(original, (timing, *costs))
    return original, costs


def assess(report, original):
    from gfn_discovery_resident_receipt import registers
    from gfn_discovery_signed_middle_receipt import assess_rows, read

    assert report["attempt"] != original["attempt"]
    assert report["elf_exit"] == 0 and report["kernels"] == first.EXPECTED
    assert report["dispatch"] == original["dispatch"]
    assert report["module"] == original["module"]
    expected = original["trial"].splitlines()[-6:-1]
    assert [int(row.split()[1]) for row in expected] == list(ENDS)
    # Both initial states, then both independent redraws and both images per draw.
    required = [expected[0]]*2 + [line for line in expected[1:] for _ in range(4)]
    lines = report["trial"].splitlines()
    assert lines[-19:] == [*required,Trial.success], "canonical residues disagree"
    for factor in (1,3):
        assert lines.count(f"KERNEL K {factor} 64 65536 1")==1
        assert lines.count(f"KERNEL R {factor} 60 65536 1")==1
    shortened = dict(report,trial="\n".join(lines[:-19]+[Trial.success]))
    rows = read(shortened, orders=ORDERS, success=Trial.success, registers=registers,
                reference_end=REFERENCE_END)
    scored = assess_rows(*rows,orders=ORDERS)["R"]
    compare_audits(report,scored)
    print("Independent timing recount and all 18 compact images agree")
    return scored


def verify(attempt, original, prior):
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_middle_reference import check_header
    from gfn_family_column_price import evaluate, evaluate_runs
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name),attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    assert receipt["zero_balance"] is True and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder,runner)
        data = Trial.payload()
        check_header(data[first.parent.HEADER])
    assert report["source"] == {name:sha256(body.encode()).hexdigest() for name,body in data.items()}
    print("Attempt, digest, manifest",attempt,receipt["report_sha256"],manifest(data))
    print("Build, trial, lease seconds, checks, estimated and billed CU",
          report["build_seconds"],report["trial_seconds"],receipt["released"]-receipt["started"],
          len(receipt["meter_checks"]),ledger["elapsed_estimate"],ledger["metered"])
    ok, *costs = assess(report,original)
    print("Second run prices")
    single = evaluate(*costs)
    print("Componentwise worst prices")
    combined = evaluate_runs(prior,costs)
    print("Confirmed timing and pricing",ok and single and combined)
    return ok and single and combined


def main():
    gfn_t4.require(__debug__,"enable verification checks")
    if "--remote" in sys.argv or sys.argv[1:]==["--status"]:
        return gfn_t4.main(Trial,__doc__)
    parser = ArgumentParser(description=__doc__,allow_abbrev=False)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verify",metavar="ATTEMPT")
    mode.add_argument("--run",metavar="MANIFEST")
    args = parser.parse_args()
    if args.verify:
        return verify(args.verify,*read_original())

    from gfn_discovery_match_t4 import manifest
    data,_ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Source manifest",digest)
    preflight(data)
    if args.run:
        from gfn_inverse_t4 import run_free
        gfn_t4.require(digest==args.run,"confirmation source changed")
        original, prior = read_original()
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        return verify(report["attempt"],original,prior)


if __name__=="__main__":
    main()
