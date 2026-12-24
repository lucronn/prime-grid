"""Check mixed prime-test arithmetic against archived control and fresh ordinary images."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

import gfn_family_join_timing as previous
import gfn_t4

prior = previous.prior
DRIVER = Path(__file__).name
REPLAY = Path(__file__).with_suffix(".cuh").name
CONTROL = "control_lift.cuh"
PROPOSAL = "proposal_lift.cuh"
ORIGINAL = "9e7af9a6a3ab4f0af33bae503382cc9c65a8f1adc4696c5a17f5159869371e71"


def mixed_arm(body):
    """Retain the audited redraw, cold restore and live path for all four spans."""
    from gfn_five_sources import _replace

    prefix, _ = body.split("    void verify() const {")
    prefix = _replace(prefix, "std::min(r/2,2)", "r/2")
    prefix = _replace(prefix, "r<4 ? mixed : plain", "mixed")
    prefix = _replace(prefix, "r<4 && exponent_bits[offset+i]", "exponent_bits[offset+i]")
    prefix = _replace(prefix, """The final four pairs
        // fork into pure squaring after the second mixed interval.""",
                      "Advance from the second redraw of the previous span.")
    return prefix+'};\n#include "'+REPLAY+'"\n'


class Trial(previous.Trial):
    name = "gfn-family-join-warm"
    driver = DRIVER
    window = 720
    identity = dict(previous.Trial.identity, calibration=name, offsets=[29, 1613, 3197, 4781],
                    steps=[1584]*4, reference_end=6364)
    files = (*previous.Trial.files, DRIVER, REPLAY, CONTROL, PROPOSAL)

    @staticmethod
    def payload():
        from gfn_discovery_match_t4 import manifest
        from gfn_family_join_warm_control import header
        from gfn_five_sources import _replace

        data = previous.Trial.payload()
        assert manifest(data) == ORIGINAL
        for name in (DRIVER, REPLAY):
            data[name] = (gfn_t4.DIR/name).read_text()
        data[CONTROL] = header(data)
        data[PROPOSAL] = header(data, proposal=True)
        data[prior.ARM] = mixed_arm(data[prior.ARM])
        unit = _replace(data[prior.UNIT], "#include <vector>", "#include <vector>\n#include <string>")
        unit = _replace(unit, '#include "incumbent.h"',
                        '#include "incumbent.h"\n#include "'+CONTROL+'"')
        unit = _replace(unit, '#include "fourth.h"',
                        '#include "fourth.h"\n#include "'+PROPOSAL+'"\n#define WARM_PROPOSAL')
        unit = _replace(unit, "        GpuSensor sensor;", r"""        GpuSensor sensor;
        proposal::Reference reference;
        const double ms_reference = elapsed([&] { reference.prepare(); });
        std::printf("PREHEAT B %d %.6f\n",warm+pairs/2*mixed,ms_reference);""")
        data[prior.UNIT] = _replace(unit, "        k.verify();\n        b.verify();",
                                    """        control::record(k);
        reference.verify(b);
        proposal::record(b);""")
        return data


def short_reference(data, folder):
    """Check the longer common script against five direct GMP powers at n=32."""
    from gfn_discovery_middle_reference import check_header
    from gfn_discovery_ordinary_ntt import CHECK
    from gfn_family_four_connected import tables
    from gfn_five_sources import _replace

    schedule = data["fourth.h"].rsplit("using timing::U;\n", 1)[1]
    bits = check_header(data["incumbent.h"].rsplit("using timing::U;\n", 1)[1])
    assert schedule.count('"'+bits+'"') == 1
    for name, source in tables(prior.RADIX).items():
        assert source.replace("#pragma once", "") in data["fourth.h"]
        (folder/name).write_text(source)
    (folder/"parity_schedule.h").write_text(schedule)
    (folder/"ordinary_transform.hpp").write_text(CHECK.split("Image direct(")[0])
    host = (gfn_t4.DIR/"gfn_discovery_ordinary_host.cpp").read_text()
    host = _replace(host, "4*length*base_value*base_value", "length*(3*base_value/2)*(3*base_value/2)")
    host = _replace(host, "abs(result[i])<=2*base_value", "2*abs(result[i])<=3*base_value")
    start = host.index("    const Big prefix =")
    end = host.index("\n}", start)
    source = folder/"reference.cpp"
    source.write_text(host[:start]+"""
    static_assert(sizeof(exponent_bits)==6366);
    verify(Big(std::string(exponent_bits,29),2));
    for (int offset : {29,1613,3197,4781}) {
        for (int i=0; i<1584; ++i) step(exponent_bits[offset+i]=='1' ? 3 : 1);
        verify(Big(std::string(exponent_bits,offset+1584),2));
    }
    std::puts("6364 ordinary transitions at n=32, five independent powers");"""+host[end:])
    binary = folder/"reference"
    run(["/usr/bin/clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, "-I", gfn_t4.DIR,
         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         source, "-lgmpxx", "-lgmp", "-o", binary], check=True, timeout=60)
    run([binary], check=True, timeout=50)


def preflight(data):
    from gfn_family_join_warm_score import self_test

    self_test()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, source in data.items():
            (folder/name).write_text(source)
        test = f"""
from gfn_family_join_warm import Trial
assert Trial.files == {Trial.files!r}
assert Trial.identity == {Trial.identity!r}
assert Trial.driver == {DRIVER!r} and Trial.window == 720
assert Trial.build("g++-13", False) == {Trial.build("g++-13", False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", test], check=True, cwd=folder, timeout=15)
        short_reference(data, folder)
    previous.isolated(data)
    prior.preflight(data)


def verify(data, attempt):
    from gfn_family_join_warm_score import assess, parse
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    entry, = ledger["history"]
    assert entry["zero_balance"] is True and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    assert report["source"] == {name: sha256(body.encode()).hexdigest() for name, body in data.items()}
    previous.isolated(data, report)
    assert report["trial_stderr"] == ""
    rows, _, _ = parse(report["trial"])
    last = rows[7, prior.ORDERS[7][-1]]
    assert float(last.midpoint+last.wall/2+last.publish+last.restore) < 1000*report["trial_seconds"]
    print("Verified 14 pinned timed kernels, both dispatch tables and all trial sources")
    print("Verified", attempt, entry["report_sha256"], "billed CU", ledger["metered"])
    print("Build, trial, receipt, release, checks", report["build_seconds"], report["trial_seconds"],
          entry["received"]-entry["started"], entry["released"]-entry["started"],
          len(entry["meter_checks"]))
    return assess(report["trial"])


def main():
    if not __debug__:
        raise RuntimeError("Enable integrity, arithmetic and timing checks")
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
        return verify(data, report["attempt"])


if __name__ == "__main__":
    main()
