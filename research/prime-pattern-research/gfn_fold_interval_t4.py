"""Time the combined GFN fold and root-pair changes against the original cooperative ring."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_ring_sustained_t4 as sustained
import gfn_t4


DRIVER = Path(__file__).name
TRANSFORM = "gfn_fold_transform.cuh"
KERNEL = "gfn_fold_ring.cuh"


def segment(control):
    """Keep the same buffers and select a distinct, strongly typed root table."""
    from gfn_five_sources import _replace

    changed = control.replace("ring::", "fold_ring::").replace("pair_transform::oct_detail", "fold_transform::detail")
    changed = _replace(changed, "void ring_resources()", "void fold_resources()")
    changed = _replace(changed, "resource(10,", "resource(15,")
    changed = _replace(changed, "resource(11,", "resource(16,")
    changed = _replace(changed, "double ring_slice(Signed& engine,",
                       "double fold_slice(Signed& engine, fold_transform::Bank* bank,")
    assert changed.count("engine.roots") == 4
    return control+"\n"+changed.replace("engine.roots", "bank")


def variants(source):
    from gfn_five_sources import _replace

    source = _replace(source, "    Vector vector;", "    Vector vector;\n    fold_transform::Bank* bank = nullptr;")
    source = _replace(source, "    ring_resources();", """    ring_resources();
    namespace revised = fold_transform::detail;
    resource(12,revised::columns<false>,512);
    resource(13,revised::columns<true>,512);
    resource(14,revised::middle,256);
    fold_resources();
    static_assert(ring::scratch_words == fold_ring::scratch_words);
    static_assert(fold_transform::words == pair_transform::words);""")
    # Prefix, damage controls and redraw use ordinary octets for both forks.
    source = _replace(source, "    soak(mixed,plain,b);", """    auto* bank = allocate<fold_transform::Bank>(fields);
    {
        const auto host = fold_transform::roots();
        check(cudaMemcpy(bank,host.data(),fields*sizeof(fold_transform::Bank),cudaMemcpyHostToDevice));
    }
    mixed.bank = plain.bank = bank;
    soak(mixed,plain,b);
    check(cudaFree(bank));""")
    return source


def cross():
    """Each uninterrupted exit must match its own six-field-checked segmented exit."""
    from gfn_five_sources import _replace

    source = (gfn_t4.DIR/"gfn_floor_interval.cuh").read_text()
    source = _replace(source, "        if (arm) engine.roots = current.vector.roots;\n", "")
    source = _replace(source, "        auto* measure = arm ? floor_slice : ring_slice;\n", "")
    source = _replace(source, "        rates[arm] = measure(engine,current.scratch,multipliers.data(),count);",
                      """        rates[arm] = arm
            ? fold_slice(engine,current.bank,current.scratch,multipliers.data(),count)
            : ring_slice(engine,current.scratch,multipliers.data(),count);""")
    start = source.index("        if (round==0) {")
    end = source.index("        check_arm(engine.input,expected", start)
    return source[:start]+"        if (round==0) engine.audit(boundary);\n"+source[end:]


def configuration(point):
    prior = sustained.configuration(point)

    class Trial(prior):
        name = "gfn-fold-interval-"+point
        driver = DRIVER
        files = (*prior.files, DRIVER, TRANSFORM, KERNEL)
        identity = dict(prior.identity, calibration=name)
        success = "PASS FOLD INTERVAL"
        window = 780

        @staticmethod
        def payload():
            import gfn_ring_interval_t4 as interval
            from gfn_five_sources import _replace
            from gfn_fold_reuse import layout
            from gfn_ring_t4 import columns

            data = prior.payload()
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            data[TRANSFORM] = columns(layout("twin_both_half")).replace("pair_transform", "fold_transform")
            ring = data[sustained.KERNEL].replace("namespace ring", "namespace fold_ring")
            ring = ring.replace("pair_transform::oct_detail", "fold_transform::detail")
            data[KERNEL] = ring.replace("pair_transform", "fold_transform")
            data[sustained.SEGMENT] = segment(data[sustained.SEGMENT])
            unit = "gfn_pair_trial.cu"
            include = f'#include "{sustained.KERNEL}"'
            data[unit] = _replace(data[unit], include, include+f'\n#include "{KERNEL}"')
            data[unit] = _replace(data[unit], prior.success, Trial.success)
            schedule = interval.configuration(point).payload()
            for name in ("gfn_pair_common.cuh", "gfn_warp_soak.cuh"):
                data[name] = schedule[name]
            data["gfn_warp_cross.cuh"] = cross()
            harness = sustained.prior.variants.HARNESS
            data[harness] = variants(data[harness])
            reference = sustained.prior.variants.soak.scalar.warp.HARNESS
            text = _replace(data[reference], "ring_slice(vector,scratch,", "fold_slice(vector,bank,scratch,")
            data[reference] = _replace(text, "measure_slice(octet)",
                                       "ring_slice(octet,scratch,plan.multiplier+start,count)")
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
        mode.add_argument("--run", action="store_true", help="one supervised free T4")
        mode.add_argument("--status", action="store_true")
        mode.add_argument("--verify", metavar="ATTEMPT")
        args = cli.parse_args()
        trial = configuration(args.point)
        if args.run:
            from gfn_fold_interval_replay import MANIFESTS
            from gfn_inverse_t4 import run_free
            from gfn_warp_replay import source_manifest

            gfn_t4.require(source_manifest(trial)[1] in MANIFESTS[args.point], "unexpected fold trial")
            run_free(trial)
        else:
            sys.argv[1:] = ["--status"] if args.status else ["--verify", args.verify]
            gfn_t4.main(trial, __doc__)
