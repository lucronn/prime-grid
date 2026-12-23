"""Compare uninterrupted d=538 parity and shift-four control blocks on a free T4."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_discovery_match_t4 as match
import gfn_t4


DRIVER = Path(__file__).name
HEADERS = ("gfn_discovery_ordinary_ntt.cuh", "gfn_discovery_ordinary_carry.cuh",
           "gfn_discovery_ordinary_compare.h", "gfn_discovery_ordinary_check.cuh")
CONSTANTS = "gfn_discovery_ordinary_constants.h"
WEIGHTS = "gfn_discovery_ordinary_weights.h"
OMIT = ("gfn_discovery_match_warm.h", "gfn_discovery_parity_restart.h",
        "gfn_discovery_parity_oracle.h", "parity_constants.hpp")


def prepare(source):
    """The first mixed square now includes a triple. Check both possible wraps."""
    from gfn_five_sources import _replace

    source = _replace(source, '#include "gfn_discovery_parity_oracle.h"', f'#include "{CONSTANTS}"')
    source = _replace(source, "namespace ref = parity_oracle;", "namespace ref = ordinary_constants;")
    source = _replace(source, "ref::n==length", "ref::length==length")
    # Replace the 484-specific oracle with the independent complete block replay.
    source = source[:source.index("void oracle(")]+source[source.index("void check_witness("):]
    source = _replace(source, "    oracle(arms[0],false);\n    oracle(arms[1],true);\n", "")
    source = _replace(source, "exponent_bits[1]=='0'", "exponent_bits[1]=='1'")
    source = _replace(source, "const U multiplier = 1;", "const U multiplier = 3;")
    source = _replace(source, "Squaring 3/d gives digits [wrap, 0, ..., (d*wrap-9)*S].",
                      "Tripling the square gives [wrap, 0, ..., (d*wrap-27)*S].")
    source = _replace(source, "484*last_draw < 9*65536", "538*last_draw < 27*65536")
    source = _replace(source, "484LL*wrap-9", "538LL*wrap-27")
    source = _replace(source, "ref::prime[j]", "ref::fields[j]")
    source = _replace(source, "ref::scale[j]", "ref::scales[j]")
    source = _replace(source, "1212,1220", "3284,3292")
    source = _replace(source, "20261221951ULL", "20261221538ULL")
    start = source.index("        std::vector<U> host(words);", source.index("        commit(phase);"))
    end = source.index("    }\n    const auto damage", start)
    return source[:start]+'        std::printf("WARM %d %08X 3\\n",phase,prefix);\n'+source[end:]


def grouped(source):
    """Hold the same engine for twelve existing calls including their final exits."""
    start = source.index("    const int offset = round/2")
    end = source.index("    check_all(finish);", start)
    return source[:start]+r"""    constexpr int scored[] = {0,1,2,3,0,2};
    const int row = ((round<14 ? round : scored[round-14])+phase)%4;
    const int count = plan.count/12;
    require(count*12==plan.count,"unequal timing slices");
    std::printf("REPLAY %d %d %d %d\n",round,phase,plan.count,plan.triples);
    double rates[12][4] = {};
    for (int arm : orders[row]) {
        for (int part=0; part<12; ++part) {
            const auto measure = [&](auto& engine) {
                return elapsed([&] {
                    for (int i=part*count; i<(part+1)*count; ++i) engine.step(plan.multiplier[i]);
                },count);
            };
            switch (arm) {
                case 0: rates[part][arm] = parity_match::measure(part,count); break;
                case 1: rates[part][arm] = measure(current.paired); break;
                case 2: rates[part][arm] = ring_slice(current.vector,current.scratch,
                                                      plan.multiplier+part*count,count); break;
                case 3: rates[part][arm] = measure(current.duplicate); break;
            }
        }
    }
    for (int part=0; part<12; ++part) {
        const auto& r = rates[part];
        std::printf("CROSS %d %d %d %.7f %.7f %.7f %.7f\n",part,row,count,r[0],r[1],r[2],r[3]);
    }
"""+source[end:]


def configuration(point):
    if point != "four":
        raise ValueError("the ordinary trial uses the shift-four control")
    original = match.configuration(point)
    kept = tuple(name for name in original.files if name not in OMIT)

    class Trial(original):
        name = "gfn-discovery-ordinary-four"
        driver = DRIVER
        files = (*kept, DRIVER, *HEADERS, CONSTANTS, WEIGHTS)
        identity = dict(original.identity, calibration=name)
        success = "PASS DISCOVERY ORDINARY"

        @staticmethod
        def payload():
            import gfn_discovery_ordinary as reference
            from gfn_discovery_match_receipt import MANIFESTS
            from gfn_discovery_parity_kernel import sources
            from gfn_five_sources import _replace

            data = original.payload()
            gfn_t4.require(match.manifest(data) in MANIFESTS[point], "original payload drift")
            for key in OMIT:
                del data[key]
            for filename in (DRIVER, *HEADERS):
                data[filename] = (gfn_t4.DIR/filename).read_text()
            data[CONSTANTS] = reference.constants()
            data[WEIGHTS] = reference.carry_table()
            data["parity_schedule.h"] = reference.schedule()
            for key, body in sources(reference.plan()).items():
                if key == "square.cu":
                    continue
                filename = match.RENAMES.get(key, key)
                revised = match.isolate(body)
                if filename not in ("gfn_discovery_direct_plan.h", "gfn_parity_oriented.cuh"):
                    gfn_t4.require(data[filename] == revised, "unplanned kernel change "+filename)
                data[filename] = revised
            data[match.PREPARE] = prepare(data[match.PREPARE])
            unit = _replace(data[match.UNIT], '#include "gfn_discovery_match_warm.h"\n', "")
            unit = _replace(unit, f'#include "{match.PREPARE}"',
                            f'#include "{match.PREPARE}"\n#include "gfn_discovery_ordinary_check.cuh"')
            data[match.UNIT] = _replace(unit, "    }\n}\n\nvoid begin(",
                                        "    }\n    ordinary_check::run();\n}\n\nvoid begin(")
            data["gfn_warp_cross.cuh"] = grouped(data["gfn_warp_cross.cuh"])
            data["gfn_pair_trial.cu"] = _replace(data["gfn_pair_trial.cu"], original.success, Trial.success)
            return data

    return Trial


def main():
    if not __debug__:
        raise RuntimeError("enable hardware and receipt checks")
    trial = configuration("four")
    if "--remote" in sys.argv:
        return gfn_t4.main(trial, __doc__)
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--status", action="store_true")
    mode.add_argument("--run", action="store_true")
    mode.add_argument("--verify", metavar="ATTEMPT")
    args = cli.parse_args()
    if args.status:
        return gfn_t4.main(trial, __doc__)
    if args.verify:
        from gfn_discovery_ordinary_receipt import verify
        return verify("four", args.verify)
    data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
    digest = match.manifest(data)
    print("Files", len(data), "manifest", digest)
    if args.run:
        from gfn_discovery_ordinary_receipt import MANIFESTS, verify
        from gfn_inverse_t4 import run_free

        gfn_t4.require(digest in MANIFESTS["four"], "unregistered trial sources")
        trial.payload = staticmethod(lambda: data)
        report = run_free(trial)
        return verify("four", report["attempt"])


if __name__ == "__main__":
    main()
