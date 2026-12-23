"""Run matched original and parity-assisted generalized Fermat intervals on a free T4."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_ring_sustained_t4 as sustained
import gfn_t4


DRIVER = Path(__file__).name
KERNEL = "gfn_skip_ring.cuh"
TRANSFORM = "gfn_skip_transform.cuh"
BRIDGE = "gfn_skip_bridge.cuh"
GENERATED = (KERNEL, TRANSFORM, BRIDGE, "gfn_skip_oriented.cuh", "gfn_skip_carry.cuh",
             "gfn_skip_plan.h", "gfn_skip_refresh.cuh", "gfn_skip_refresh_plan.h",
             "gfn_skip_export.cuh", "gfn_skip_export_plan.h")


def headers(point):
    """Namespace the checked arithmetic and boundary sources for side-by-side use."""
    from tempfile import TemporaryDirectory
    import gfn_skip_bridge as bridge
    import gfn_skip_carry as carry
    import gfn_skip_ring as ring

    staged = ring.sources("skipped_"+point)
    shift, d, _ = carry.CASES[point]
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        carry.stage(folder, d, shift)
        for name in ("gfn_dither_refresh.cuh", "gfn_refresh_plan.h",
                     "gfn_dither_export.cuh", "gfn_export_plan.h"):
            staged[name] = (folder/name).read_text()
    result = {BRIDGE: bridge.header()}
    names = (("pair_transform", "skip_transform"), ("oriented", "skip_oriented"),
             ("dither_carry", "skip_carry"), ("dither_plan", "skip_plan"),
             ("dither_refresh", "skip_refresh"), ("dither_export", "skip_export"),
             ("gfn_refresh_plan", "gfn_skip_refresh_plan"), ("gfn_export_plan", "gfn_skip_export_plan"),
             ("gfn_ring_kernel", "gfn_skip_ring"), ("namespace ring", "namespace skip_ring"))
    for name, body in staged.items():
        if name in ("square.cu", "gfn_dither_ntt.h"):
            continue
        for before, after in names:
            name = name.replace(before, after)
            body = body.replace(before, after)
        result[name] = body
    assert set(result) == set(GENERATED)
    return result


def segment(control):
    """The cooperative launch copies current pointer values before the next swap."""
    from gfn_five_sources import _replace

    revised = control.replace("ring::", "skip_ring::").replace("pair_transform::oct_detail",
                                                               "skip_transform::detail")
    revised = _replace(revised, "void ring_resources()", "void skip_resources()")
    revised = _replace(revised, "resource(10,", "resource(17,")
    revised = _replace(revised, "resource(11,", "resource(18,")
    revised = _replace(revised, "double ring_slice(Signed& engine,", "double skip_slice(Vector& engine,")
    revised = _replace(revised, "&engine.roots,&engine.draws};",
                       "&engine.roots,&engine.draws,&engine.parity,&engine.next};")
    launch = "check(cudaLaunchCooperativeKernel(kernel,skip_ring::blocks,skip_ring::threads,args,0,nullptr));"
    revised = _replace(revised, launch, launch+"\n                std::swap(engine.parity,engine.next);")
    revised = _replace(revised, "oct_carry::launch<true>(engine.work,nullptr,engine.draws,engine.input,nullptr,",
                       "skip_carry::launch<true>(engine.work,engine.parity,engine.draws,engine.input,engine.next,")
    revised = _replace(revised, "multipliers[count-1]);",
                       "multipliers[count-1]);\n        std::swap(engine.parity,engine.next);")
    return control+"\n"+revised


def engine(unit):
    """Use the control's complete audit, with independent fields and a parity check."""
    from gfn_five_sources import _replace

    start = unit.index("struct Signed {")
    end = unit.index("\n};", start)+3
    revised = unit[start:end].replace("struct Signed", "struct Vector")
    revised = revised.replace("pair_transform", "skip_transform").replace("oriented::", "skip_oriented::")
    revised = revised.replace("pair_export", "skip_export").replace("pair_carry", "skip_carry")
    revised = _replace(revised, "    void seed() {", """    uint8_t* parity = allocate<uint8_t>(size);
    uint8_t* next = allocate<uint8_t>(size);

    void seed() {
        check(cudaMemset(parity,0,size));
        check(cudaMemset(parity,1,1));""")
    revised = _replace(revised, "work,nullptr,draws,input,nullptr,multiplier);",
                       "work,parity,draws,input,next,multiplier);\n        std::swap(parity,next);")
    revised = _replace(revised, "input,nullptr,b.wide", "input,parity,b.wide")
    revised = _replace(revised, "        damage(b.wide);", "        damage(parity+size-1);\n        damage(b.wide);")
    return unit[:end]+"\n\n"+revised+unit[end:]


MATCH_START = r"""
    double match_start(Boundary& b) {
        b.reference.read(six);
        const double source = octet.audit(b);
        // The source and destination must validate against the same frozen
        // wide digits and wrap witness. Publish only after both checks.
        Vector staged = vector;
        std::swap(staged.input,staged.work);
        std::swap(staged.parity,staged.next);
        const double conversion = wall_ms([&] {
            skip_bridge::convert<<<size/skip_bridge::threads,skip_bridge::threads>>>(
                octet.input,staged.input,staged.parity);
            check(cudaGetLastError());
            require(staged.validate(b),"start conversion failed");
        });
        vector = staged;
        return source+conversion;
    }

"""


def variants(source):
    from gfn_five_sources import _replace

    source = _replace(source, "using Vector = Octet;\n", "")
    source = _replace(source, "Phase(pair_transform::Bank* roots, pair_transform::Bank* oct_roots)",
                      "Phase(pair_transform::Bank* roots, pair_transform::Bank* oct_roots, skip_transform::Bank* bank)")
    source = _replace(source, "vector{{oct_roots,tables.draws}}", "vector{bank,tables.draws}")
    source = _replace(source, "    void prepare(Boundary& b, int interval) {",
                      MATCH_START+"    void prepare(Boundary& b, int interval) {")
    source = _replace(source, "        const double third = refresh(vector);", """        const double third = wall_ms([&] {
            skip_refresh::launch(vector.input,vector.parity,tables.draws,vector.work,vector.next);
            check(cudaGetLastError());
        });
        std::swap(vector.input,vector.work);
        std::swap(vector.parity,vector.next);""")
    source = _replace(source, "    damage(actual.vector+pair_transform::words-1,4u);", """    damage(actual.vector+pair_transform::words-1,4u);
    uint8_t saved;
    check(cudaMemcpy(&saved,actual.parity,1,cudaMemcpyDeviceToHost));
    const uint8_t changed = saved^1;
    check(cudaMemcpy(actual.parity,&changed,1,cudaMemcpyHostToDevice));
    check_image(actual,expected,alarm,"missed parity mismatch",8u);
    check(cudaMemcpy(actual.parity,&saved,1,cudaMemcpyHostToDevice));
    check_image(actual,expected,alarm,"failed parity restoration");""")
    source = _replace(source, "    ring_resources();", """    ring_resources();
    namespace revised = skip_transform::detail;
    resource(12,revised::columns<false>,512);
    resource(13,revised::columns<true>,512);
    resource(14,revised::middle,256);
    resource(15,skip_carry::carry<true,1>,256);
    resource(16,skip_carry::carry<true,3>,256);
    skip_resources();
    static_assert(ring::scratch_words == skip_ring::scratch_words);
    static_assert(skip_transform::words == pair_transform::words);
    static_assert(skip_bridge::size == size && size%skip_bridge::threads == 0);""")
    source = _replace(source, "    Phase mixed(roots,oct_roots), plain(roots,oct_roots);",
                      """    auto* bank = allocate<skip_transform::Bank>(fields);
    {
        const auto host = skip_transform::roots();
        check(cudaMemcpy(bank,host.data(),fields*sizeof(skip_transform::Bank),cudaMemcpyHostToDevice));
    }
    Phase mixed(roots,oct_roots,bank), plain(roots,oct_roots,bank);""")
    source = _replace(source, "DAMAGE 18", "DAMAGE 20")
    return _replace(source, "    soak(mixed,plain,b);", r"""    std::printf("BRIDGE 0 %.7f\n",mixed.match_start(b));
    std::printf("BRIDGE 1 %.7f\n",plain.match_start(b));
    soak(mixed,plain,b);
    check(cudaFree(bank));""")


def snapshots(source):
    from gfn_five_sources import _replace

    source = _replace(source, "    U* vector;", "    U* vector;\n    uint8_t* parity;")
    source = _replace(source, "phase.vector.input};", "phase.vector.input,phase.vector.parity};")
    source = _replace(source, "    if (mismatch) atomicOr(alarm,mismatch);",
                      """    if (i<size && actual.parity && actual.parity[i]!=expected.parity[i]) mismatch |= 8u;
    if (mismatch) atomicOr(alarm,mismatch);""")
    source = _replace(source, "    check(cudaMemcpy(dst.vector,src.vector,bytes,cudaMemcpyDeviceToDevice));",
                      """    check(cudaMemcpy(dst.vector,src.vector,bytes,cudaMemcpyDeviceToDevice));
    check(cudaMemcpy(dst.parity,src.parity,size,cudaMemcpyDeviceToDevice));""")
    source = _replace(source, "stride = 3*words;", "stride = 3*words+size/sizeof(U);")
    return _replace(source, "first+2*words};",
                    "first+2*words,reinterpret_cast<uint8_t*>(first+3*words)};")


def configuration(point):
    prior = sustained.configuration(point)

    class Trial(prior):
        name = "gfn-skip-interval-"+point
        driver = DRIVER
        files = (*prior.files, DRIVER, *GENERATED)
        identity = dict(prior.identity, calibration=name)
        success = "PASS SKIP INTERVAL"
        window = 780

        @staticmethod
        def payload():
            import gfn_ring_interval_t4 as interval
            from gfn_five_sources import _replace

            data = prior.payload()
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            data.update(headers(point))
            unit = "gfn_pair_trial.cu"
            include = f'#include "{sustained.KERNEL}"'
            data[unit] = _replace(engine(data[unit]), include, include+f'\n#include "{KERNEL}"'
                                  +f'\n#include "gfn_skip_export.cuh"\n#include "{BRIDGE}"')
            data[unit] = _replace(data[unit], prior.success, Trial.success)
            data[sustained.SEGMENT] = segment(data[sustained.SEGMENT])
            schedule = interval.configuration(point).payload()
            data["gfn_pair_common.cuh"] = schedule["gfn_pair_common.cuh"]
            data["gfn_warp_soak.cuh"] = snapshots(schedule["gfn_warp_soak.cuh"])
            data["gfn_warp_cross.cuh"] = (gfn_t4.DIR/"gfn_skip_cross.cuh").read_text()
            harness = sustained.prior.variants.HARNESS
            data[harness] = variants(data[harness])
            reference = sustained.prior.variants.soak.scalar.warp.HARNESS
            text = _replace(data[reference], "ring_slice(vector,scratch,", "skip_slice(vector,scratch,")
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
            from gfn_skip_interval_replay import MANIFESTS
            from gfn_inverse_t4 import run_free
            from gfn_warp_replay import source_manifest

            gfn_t4.require(source_manifest(trial)[1] in MANIFESTS[args.point], "unexpected parity trial")
            run_free(trial)
        else:
            sys.argv[1:] = ["--status"] if args.status else ["--verify", args.verify]
            gfn_t4.main(trial, __doc__)
