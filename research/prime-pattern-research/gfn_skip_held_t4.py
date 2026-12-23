"""Time the raw held inverse against the sustained original ring on a free T4."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_skip_wings_t4 as wings
import gfn_t4


DRIVER = Path(__file__).name


def seed(point):
    """Two signed base-C digits of 3S in the packed eleven-field representation."""
    from gfn_skip_scale_split import FIELDS, RADICES, S

    radix = RADICES[point]
    high, low = divmod(3*S, radix)
    if 2*low >= radix:
        low -= radix
        high += 1
    assert low+high*radix == 3*S and 0 < 2*high < radix
    digits = []
    for q in FIELDS:
        values = tuple(x*pow(2, -64, q) % q for x in (low, high))
        assert all((value*(1 << 64)-x) % q == 0 for value, x in zip(values, (low, high), strict=True))
        digits.append("            {"+", ".join(map(str, values))+"}")
    return """    void seed() {
        constexpr U words[skip_transform::fields][2] = {
"""+",\n".join(digits)+"""
        };
        constexpr uint8_t bits[2] = {"""+f"{low&1}, {high&1}"+"""};
        check(cudaMemset(parity,0,size));
        check(cudaMemcpy(parity,bits,sizeof(bits),cudaMemcpyHostToDevice));
        check(cudaMemset(input,0,bytes));
        for (int j=0; j<skip_transform::fields; ++j)
            check(cudaMemcpy(input+j*size,words[j],sizeof(words[j]),cudaMemcpyHostToDevice));
    }
"""


def scaled_worker(data, point):
    from gfn_five_sources import _replace
    from gfn_skip_held import sources
    from gfn_skip_held_equivalence import patch
    from gfn_skip_interval_t4 import MATCH_START

    for name, body in sources("raw", point).items():
        if name in ("square.cu", "gfn_dither_ntt.h"):
            continue
        for before, after in (("pair_transform", "skip_transform"), ("oriented", "skip_oriented"),
                              ("dither_carry", "skip_carry"), ("dither_plan", "skip_plan"),
                              ("gfn_ring_kernel", "gfn_skip_ring"), ("namespace ring", "namespace skip_ring")):
            name = name.replace(before, after)
            body = body.replace(before, after)
        assert name in data
        data[name] = body

    validator = "quartet_lazy_validate.cpp"
    data[validator] = patch(data[validator])
    unit = "gfn_pair_trial.cu"
    prefix, vector = data[unit].split("struct Vector {")
    prefix = _replace(prefix, "namespace pair_trial {", """bool verify_scaled_equivalent(const uint32_t*, const uint32_t*, const uint8_t*);

namespace pair_trial {""")
    start = vector.index("    void seed()")
    end = vector.index("    void step(", start)
    vector = vector[:start]+seed(point)+"\n"+vector[end:]
    # Keep the ordinary signed export intact for the independent GMP prefix
    # test. The scaled device image and witness still feed the damage checks.
    vector = _replace(vector, "check(cudaMemcpy(b.exported.data(),b.wide,wide_bytes",
                      """std::vector<U> scaled(transform::words);
        check(cudaMemcpy(scaled.data(),b.wide,wide_bytes""")
    vector = _replace(vector, "verify_equivalent(b.exported.data(),", "verify_scaled_equivalent(scaled.data(),")
    data[unit] = prefix+"struct Vector {"+vector

    # Both phases already start at a verified scaled state. Each prepare()
    # refreshes that state with fresh draws and audits all three exports.
    harness = "gfn_warp_variants.cuh"
    body = _replace(data[harness], MATCH_START, "\n")
    for phase, name in enumerate(("mixed", "plain")):
        body = _replace(body, f'    std::printf("BRIDGE {phase} %.7f\\n",{name}.match_start(b));\n', "")
    data[harness] = body


def configuration(point):
    prior = wings.configuration(point)

    class Trial(prior):
        name = "gfn-skip-held-"+point
        driver = DRIVER
        files = (*prior.files, DRIVER)
        identity = dict(prior.identity, calibration=name)
        success = "PASS SKIP HELD"

        @staticmethod
        def payload():
            from gfn_five_sources import _replace

            data = prior.payload()
            scaled_worker(data, point)
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            unit = "gfn_pair_trial.cu"
            data[unit] = _replace(data[unit], prior.success, Trial.success)
            return data

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
        gfn_t4.main(configuration(POINT), __doc__)
    else:
        cli = ArgumentParser(description=__doc__, allow_abbrev=False)
        cli.add_argument("--point", choices=("one", "four"), required=True)
        mode = cli.add_mutually_exclusive_group(required=True)
        mode.add_argument("--run", action="store_true")
        mode.add_argument("--status", action="store_true")
        mode.add_argument("--verify", metavar="ATTEMPT")
        args = cli.parse_args()
        trial = configuration(args.point)
        if args.run:
            from gfn_inverse_t4 import run_free
            from gfn_skip_held_replay import MANIFESTS
            from gfn_warp_replay import source_manifest

            gfn_t4.require(source_manifest(trial)[1] in MANIFESTS[args.point], "unexpected held trial")
            run_free(trial)
        else:
            sys.argv[1:] = ["--status"] if args.status else ["--verify", args.verify]
            gfn_t4.main(trial, __doc__)
