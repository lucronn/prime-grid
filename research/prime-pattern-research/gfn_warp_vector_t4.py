"""Check a four-word shared transpose against two copies of the paired GFN reference."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_t4
import gfn_warp_calibrated_t4 as calibrated
from gfn_warp_calibrated_t4 import variants


DRIVER = Path(__file__).name
CROSS = "gfn_warp_cross.cuh"


def vector_middle():
    """Compile one new middle pass, sharing the scalar octet's roots and columns."""
    import gfn_warp_vector as vector

    source = vector.layout(vector.octet.layout())
    helpers = source.index("struct alignas(16) TileWord")
    columns = source.index("template<int Stride>\nPAIR_INLINE int column_slot", helpers)
    middle = source.index("__global__ void __launch_bounds__(256,3) middle", columns)
    end = source.index("} // namespace detail", middle)
    # The two fragments open and close the same CUDA guard.
    return ("namespace vec_detail {\nusing namespace oct_detail;\n"+
            source[helpers:columns]+source[middle:end]+"} // namespace vec_detail\n")


def harness(source):
    from gfn_five_sources import _replace

    start = source.index("struct Octet")
    end = source.index("struct Quartet")
    branch = source[start:end].replace("Octet", "Vector")
    branch = _replace(branch, "kernels::middle", "pair_transform::vec_detail::middle")
    source = source[:end]+branch+source[source.index("struct Phase"):]
    source = source.replace("Quartet", "Vector").replace("quartet", "vector")
    source = _replace(source, "    Signed paired;", "    Signed paired;\n    Signed duplicate;")
    source = _replace(source, "pair_transform::Bank* quad_roots, ", "")
    source = _replace(source, "vector{{quad_roots,tables.draws}}",
                      "duplicate{roots,tables.draws}, vector{{oct_roots,tables.draws}}")
    start = source.index("    namespace revised")
    end = source.index("    Boundary b;", start)
    return source[:start]+"""    namespace oct = pair_transform::oct_detail;
    resource(0,kernels::columns<false>,512);
    resource(1,kernels::columns<true>,512);
    resource(2,kernels::middle,256);
    resource(3,pair_carry::carry<true,1>,256);
    resource(4,pair_carry::carry<true,3>,256);
    resource(5,oct::columns<false>,512);
    resource(6,oct::columns<true>,512);
    resource(7,oct::middle,256);
    resource(8,oct_carry::carry<true,1>,256);
    resource(9,oct_carry::carry<true,3>,256);
    resource(10,pair_transform::vec_detail::middle,256);

    using Bank = pair_transform::Bank;
    constexpr int fields = pair_transform::fields;
    auto* roots = allocate<Bank>(fields);
    auto* oct_roots = allocate<Bank>(fields);
    {
        std::vector<Bank> host(fields);
        for (int j=0; j<fields; ++j) kernels::make_roots(&host[j],oriented::primes[j]);
        check(cudaMemcpy(roots,host.data(),fields*sizeof(Bank),cudaMemcpyHostToDevice));
        for (int j=0; j<fields; ++j) oct::make_roots(&host[j],oriented::primes[j]);
        check(cudaMemcpy(oct_roots,host.data(),fields*sizeof(Bank),cudaMemcpyHostToDevice));
    }
    Phase mixed(roots,oct_roots), plain(roots,oct_roots);
"""+_replace(source[end:], "    check(cudaFree(quad_roots));\n", "")


def snapshots():
    """Retain the independently audited two-block setup and the same snapshots."""
    from gfn_five_sources import _replace

    source = variants.snapshots((gfn_t4.DIR/variants.soak.SOAK).read_text())
    source = source.replace("dense", "octet").replace("quartet", "vector")
    source = _replace(source, "void soak(Phase& mixed", f'#include "{CROSS}"\n\nvoid soak(Phase& mixed')
    start = source.index("    for (int round=0;")
    end = source.index("    check(cudaFree(storage));", start)
    return source[:start]+"""    for (int round=0; round<10; ++round) {
        for (int j=0; j<2; ++j) {
            const int phase = j^DITHER_REVERSE;
            Phase& current = phase ? plain : mixed;
            four_way(current,Block(phase,1),boundary,snapshot(phase,0),snapshot(phase,1),round,phase);
        }
    }
"""+source[end:]


def configuration(point):
    original = calibrated.configuration(point)
    warp = variants.soak.scalar.warp

    class Trial(original):
        name = "gfn-warp-vector-"+point
        driver = DRIVER
        files = tuple(f for f in original.files if f not in (variants.QUAD, variants.PLAN))+(DRIVER, CROSS)
        identity = dict(original.identity, calibration=name)
        success = "PASS VECTOR"

        @staticmethod
        def payload():
            from gfn_five_sources import _replace

            data = original.payload()
            for name in (DRIVER, CROSS):
                data[name] = (gfn_t4.DIR/name).read_text()
            data[variants.HARNESS] = harness(data[variants.HARNESS])
            data[warp.HARNESS] = _replace(data[warp.HARNESS], "measure_slice(quartet)", "measure_slice(vector)")
            data[variants.soak.SOAK] = snapshots()

            layout = "gfn_pair_transform.cuh"
            source = data[layout]
            first = source.index("namespace warp_detail {")
            octet = source.index("namespace oct_detail {", first)
            last = source.index("} // namespace oct_detail", octet)+len("} // namespace oct_detail")
            data[layout] = source[:first]+source[octet:last]+"\n"+vector_middle()+source[last:]
            del data[variants.QUAD], data[variants.PLAN]
            unit = "gfn_pair_trial.cu"
            code = _replace(data[unit], f'#include "{variants.QUAD}"\n', "")
            data[unit] = _replace(code, original.success, Trial.success)
            return data

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
        gfn_t4.main(configuration(POINT), __doc__)
    else:
        from gfn_inverse_t4 import run_free

        parser = ArgumentParser(description=__doc__, allow_abbrev=False)
        parser.add_argument("--point", choices=variants.soak.scalar.warp.grid.CASES, required=True)
        mode = parser.add_mutually_exclusive_group()
        mode.add_argument("--run", action="store_true", help="run one supervised free T4 trial")
        mode.add_argument("--status", action="store_true", help="read the Colab usage meter")
        mode.add_argument("--verify", nargs="?", const="", metavar="ATTEMPT")
        args = parser.parse_args()
        trial = configuration(args.point)
        if args.run:
            run_free(trial)
        else:
            sys.argv[1:] = []
            if args.status:
                sys.argv.append("--status")
            if args.verify is not None:
                sys.argv.extend(["--verify", args.verify])
            gfn_t4.main(trial, __doc__)
