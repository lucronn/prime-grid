"""Measure the cost of each group of launches in the verified mixed prime-test prefix."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

import gfn_family_join_warm as warm
import gfn_t4

prior = warm.prior
DRIVER = Path(__file__).name
TRACE = Path(__file__).with_suffix(".cuh").name
OBSERVED = "observed_arm.cuh"
ORDERS = [order.replace("B", "J").replace("K", "B") for order in prior.ORDERS]


def instrument(source):
    """Clone only the host launch loop. The two outer events stay in Arm::run."""
    from gfn_five_sources import _replace

    segment = source.split("namespace parity_segment {", 1)[1].split(
        "} // namespace parity_segment", 1)[0]
    start = segment.index("inline void enqueue(")
    body = segment[start:segment.index("inline void advance(", start)]
    body = _replace(body, "enqueue(", "observed(")
    body = _replace(body, "bool cooperative) {", """Trace& trace) {
    constexpr bool cooperative = true;
    timing::require(count==Trace::steps && trace.used==0,"incorrect trace span");
    validate(engine,multipliers,count);""")
    error = "checked(cudaGetLastError());"
    assert body.count(error) == 4
    # Opening, middle, final inverse. The last exit uses the enclosing stop event.
    body = body.replace(error, error+"\n            trace.mark();", 3)
    body = _replace(body, "            trace.mark();\n        if (cooperative",
                    "        trace.mark();\n        if (cooperative")
    launch = "args, ring::shared_bytes, nullptr));"
    body = _replace(body, launch, launch+"\n            trace.mark();")
    assert body.count("trace.mark();") == 4
    return "namespace parity_segment {\n"+body+"}\n"


def observed_arm(data):
    from gfn_five_sources import _replace

    body = _replace(data[prior.ARM], "void run(int r, const Draws& table)",
                    "void run(int r, const Draws& table, State& cold, Trace* trace)")
    body = _replace(body, "        segment::advance(live,factors,count,true);", """        if (trace)
            segment::observed(live,factors,count,*trace);
        else
            segment::advance(live,factors,count,true);""")
    body = _replace(body, "        auto& cold = saved[r+1];\n", "")
    body = _replace(body, "r,label,offset,count,threes", "r,trace ? 'J' : label,offset,count,threes")
    body = _replace(body, "refresh,out,in);",
                    "refresh,out,in);\n        if (trace) trace->report(r,factors,first,last);")
    return '#include "'+TRACE+'"\n'+instrument(data["fourth.h"])+body


def paired_unit(source):
    from gfn_five_sources import _replace

    def orders(labels):
        return "{"+",".join(map(json.dumps, labels))+"}"

    source = _replace(source, orders(prior.ORDERS), orders(ORDERS))
    marker = '#define WARM_PROPOSAL\n#include "'+prior.ARM+'"'
    source = _replace(source, marker, marker.replace(prior.ARM, OBSERVED))
    start = source.index("        proposal::Reference reference;")
    end = source.index("        for (int r=0; r<pairs; ++r)", start)
    source = source[:start]+"""        auto trace = std::make_unique<proposal::Trace>();
        auto observed = std::make_unique<State[]>(pairs);
"""+source[end:]
    source = _replace(source, """                if (order[r][slot]=='K') k.run(r,table);
                else b.run(r,table);""", """                if (order[r][slot]=='J')
                    b.run(r,table,observed[r],trace.get());
                else
                    b.run(r,table,b.saved[r+1],nullptr);""")
    return _replace(source, """        control::record(k);
        reference.verify(b);
        proposal::record(b);
        std::puts("PASS ROTATED PAIR");""", """        const State& start = k.saved[0];
        control::column_lift::record(warm,start.image.ptr,start.bits.ptr);
        proposal::record(b);
        std::puts("OBSERVED J");
        for (int r=0; r<pairs; ++r) {
            const State& cold = observed[r];
            proposal::column_lift::record(warm+(r/2+1)*mixed,cold.image.ptr,cold.bits.ptr);
        }
        std::puts("PASS STAGE PAIR");""")


class Trial(warm.Trial):
    name = "gfn-family-join-stage"
    driver = DRIVER
    window = 420
    success = "PASS STAGE PAIR"
    files = (*warm.Trial.files, DRIVER, TRACE, OBSERVED)
    identity = dict(warm.Trial.identity, calibration=name, orders=ORDERS, events=3171)

    @staticmethod
    def payload():
        import gfn_family_join_stage_control as control

        data = warm.Trial.payload()
        control.self_test(data)
        for name in (DRIVER, TRACE):
            data[name] = (gfn_t4.DIR/name).read_text()
        data[OBSERVED] = observed_arm(data)
        data[prior.UNIT] = paired_unit(data[prior.UNIT])
        return data


def preflight(data):
    from gfn_discovery_middle_reference import check_header
    from gfn_family_join_stage_score import self_test

    self_test()
    bits = check_header(data["incumbent.h"].rsplit("using timing::U;\n", 1)[1])
    for offset, triples in zip(Trial.identity["offsets"], [800, 812, 801, 800], strict=True):
        span = bits[offset:offset+1584]
        assert len(span) == 1584 and span[-1] == "0" and span.count("1") == triples
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        test = f"""
from gfn_family_join_stage import Trial
assert Trial.files == {Trial.files!r}
assert Trial.identity == {Trial.identity!r}
assert Trial.driver == {DRIVER!r} and Trial.window == 420
assert Trial.success == 'PASS STAGE PAIR'
assert Trial.build("g++-13", False) == {Trial.build("g++-13", False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", test], check=True, cwd=folder, timeout=15)
        warm.short_reference(data, folder)
    warm.previous.isolated(data)
    prior.preflight(data)
    print("Verified schedule, archived control images, damaged-log checks and staged imports")


def verify(data, attempt):
    from gfn_family_join_stage_score import assess, parse
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    entry, = ledger["history"]
    assert entry["zero_balance"] is True and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    assert report["source"] == {name: sha256(body.encode()).hexdigest() for name, body in data.items()}
    warm.previous.isolated(data, report)
    assert report["trial_stderr"] == ""
    rows, _, _, _ = parse(report["trial"])
    last = rows[7, ORDERS[7][-1]]
    assert float(last.midpoint+last.wall/2+last.publish+last.restore) < 1000*report["trial_seconds"]
    print("Verified 14 native kernel hashes, dispatch tables, exact sources and free release")
    print("Attempt, report hash, billed CU", attempt, entry["report_sha256"], ledger["metered"])
    print("Build, trial, receipt, release seconds and meter checks", report["build_seconds"],
          report["trial_seconds"], entry["received"]-entry["started"],
          entry["released"]-entry["started"], len(entry["meter_checks"]))
    print("Trial SHA256", sha256(report["trial"].encode("ascii")).hexdigest())
    return assess(report["trial"])


def main():
    if not __debug__:
        raise RuntimeError("enable source and timing checks")
    if "--remote" in sys.argv or sys.argv[1:] == ["--status"]:
        return gfn_t4.main(Trial, __doc__)
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--verify", metavar="ATTEMPT")
    mode.add_argument("--run", metavar="MANIFEST")
    args = cli.parse_args()
    from gfn_discovery_match_t4 import manifest

    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Source manifest", digest)
    if args.verify:
        return verify(data, args.verify)
    preflight(data)
    if args.run:
        from gfn_inverse_t4 import run_free

        gfn_t4.require(args.run == digest, "source changed since preflight")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        verify(data, report["attempt"])


if __name__ == "__main__":
    main()
