"""Package and supervise one matched compact-root T4 experiment."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_t4
import gfn_tail_t4
from gfn_five_sources import _replace, adapt


DRIVER = Path(__file__).name
CASES = {
    "five": (82_162_053,5,0),
    "five-low": (77_137_917,5,1),
    "three": (90_999_989,3,1),
    "three-low": (77_137_957,3,0),
    "carry-three": (90_999_989,3,0),
    "carry-three-low": (77_137_957,3,1),
    "defer-three": (90_999_989,3,1),
    "defer-three-low": (77_137_957,3,0),
    "boundary-three": (90_999_989,3,0),
    "boundary-three-low": (77_137_957,3,1),
    "strip-three": (90_999_989,3,1),
    "strip-three-low": (77_137_957,3,0),
    "signed-three": (90_999_989,3,0),
    "signed-three-low": (77_137_957,3,1),
    "clipped-three": (2_911_999_663,3,0),
    "clipped-three-low": (2_468_413_481,3,1),
}
LOCAL = (DRIVER, "gfn_tail_t4.py", "gfn_five_sources.py", "gfn_compact.cu", "gfn_compact.cuh",
         "gfn_tail.cu", "gfn_tail.cuh", "gfn_fast_residue.cuh")


def compact_carry(source):
    """Change just the residue conversion in a separate kernel namespace."""
    begin = source.index("// Evaluate a signed three-word digit")
    end = source.index("template<U a>\n__global__ void carry",begin)
    header = '#include "gfn_fast_residue.cuh"\n'
    text = header + source[:begin] + "using gfn_fast::residue;\n\n" + source[end:]
    return text.replace("quartet_lazy","compact_carry").replace("carry_lazy","carry_compact")


def deferred_columns(source):
    """Specialize the final inverse level without duplicating the column kernel."""
    signature = "template<class Field, bool Inverse>\n__global__ void __launch_bounds__(512,2) columns"
    source = _replace(source, signature, signature.replace("bool Inverse", "bool Inverse, bool RawSum=false"))
    tail = "run<2,true,1>(x,f,w,1);"
    source = _replace(source, tail, """if constexpr (RawSum)
            gfn_deferred::final_pairs(x,f,w);
        else
            run<2,true,1>(x,f,w,1);""")
    return _replace(source, '#include "quartet_lazy_carry.cuh"',
                    '#include "quartet_lazy_carry.cuh"\n#include "gfn_deferred.cuh"')


def signed_kernel(source, shift=53):
    """Reuse the production split and center, replacing just the internal stores."""
    start = source.index("template<U a>\n__global__ void carry")
    end = source.index("    high += S(low >> 53);" if shift == 53 else "    high += (low >> 48);", start)
    kernel = source[start:end]
    kernel = _replace(kernel, "template<U a>\n__global__ void carry",
                      "template<U a, U halo>\n__global__ void carry_signed")
    kernel = _replace(kernel, "blockIdx.x*(threads-2)+lane-2", "blockIdx.x*(threads-halo)+lane-halo")
    kernel = _replace(kernel, "lane < 2 ||", "lane < halo ||")
    stores = source[source.index("    next[i] = lo & 1;", end):source.index("inline void carry_lazy", end)]
    stores = _replace(stores, "lo & 1", "U(low) & 1")
    if stores.count("residue<") != 6 or stores.count("(lo, mid, hi)") != 6:
        raise ValueError("expected six carried fields")
    stores = stores.replace("residue<", "gfn_signed_carry::encode<")
    stores = stores.replace(">(lo, mid, hi)", f",{shift}>(low, S(high))")
    launch = source[source.index("inline void carry_lazy", end):]
    launch = _replace(launch, "inline void carry_lazy", "template<unsigned halo>\ninline void carry_signed")
    launch = _replace(launch, "    constexpr unsigned threads", "    static_assert(halo == 2 || halo == 8);\n"
                      "    constexpr unsigned threads")
    launch = _replace(launch, "threads-3)/(threads-2)", "threads-halo-1)/(threads-halo)")
    for scalar in ((1, 3, 5) if shift == 53 else (1, 3)):
        launch = _replace(launch, f"quartet_lazy::carry<{scalar}>", f"quartet_lazy::carry_signed<{scalar},halo>")
    return '#include "gfn_signed_carry.cuh"\nnamespace quartet_lazy {\n' + kernel + stores + launch


def configuration(case):
    odd,witness,reverse = CASES[case]
    defer = case.startswith("defer-")
    boundary = case.startswith("boundary-")
    strip = case.startswith("strip-")
    clipped = case.startswith("clipped-")
    signed = clipped or case.startswith("signed-")
    local = (*LOCAL, "gfn_deferred.cuh") if defer else LOCAL
    if boundary:
        local = (*LOCAL, "gfn_boundary.cuh")
    if strip:
        local = (*LOCAL, "gfn_boundary.cuh", "gfn_strip_middle.cuh", "gfn_strip_columns.cuh",
                 "gfn_scaled_digit.cuh", "gfn_strip.cuh", "gfn_strip_sources.py")
    generated = ("gfn_strip_split.cuh",) if strip else ()
    if signed:
        local = (*LOCAL, "gfn_signed_carry.cuh")
        generated = ("gfn_signed_kernel.cuh",)
    if clipped:
        local = (*local, "gfn_clipped_sources.py")

    class Trial(gfn_t4.Trial):
        name = "gfn-compact-"+case
        driver = DRIVER
        files = (*local, gfn_t4.DRIVER, *gfn_t4.QUARTET, gfn_t4.SCHEDULE,
                 "gfn_compact_carry.cuh", "gfn_compact_case.py", *generated)
        identity = {"calibration":name, "odd":odd, "witness":witness, "reverse":reverse}
        window = 145
        success = "PASS COMPACT"

        @classmethod
        def payload(cls):
            data = {name:(gfn_t4.DIR/name).read_text() for name in (*local,gfn_t4.DRIVER)}
            archive = gfn_t4.DIR.parent/"eff-prime-search"
            data.update({name:(archive/name).read_text() for name in gfn_t4.QUARTET})
            if clipped:
                from gfn_clipped_sources import adapt as adapt_clipped
                adapt_clipped(data, odd)
            else:
                adapt(data,odd,witness)
            if signed:
                data["gfn_signed_kernel.cuh"] = signed_kernel(data["quartet_lazy_carry.cuh"], 48 if clipped else 53)
            if defer:
                data["quartet_lazy.cuh"] = deferred_columns(data["quartet_lazy.cuh"])
            if strip:
                from gfn_strip_sources import scaled_source
                data["gfn_strip_split.cuh"] = scaled_source(data["quartet_lazy_carry.cuh"])
            data["gfn_compact_carry.cuh"] = compact_carry(data["quartet_lazy_carry.cuh"])
            data["gfn_compact_case.py"] = f"CASE = {case!r}\n"
            return data

        @staticmethod
        def build(compiler, local_gmp):
            command = gfn_tail_t4.Trial.build(compiler,local_gmp)
            command[command.index("gfn_tail.cu")] = "gfn_compact.cu"
            index = command.index(f"-DQUARTET_ODD={gfn_t4.ODD}")
            command[index:index+1] = [f"-DQUARTET_ODD={odd}",f"-DCOMPACT_REVERSE={reverse}"]
            if case.startswith("carry-"):
                command.insert(1,"-DGFN_CARRY_ONLY")
            if defer:
                command.insert(1,"-DGFN_DEFER_ONLY")
            if boundary:
                command.insert(1,"-DGFN_BOUNDARY")
            if strip:
                command.insert(1,"-DGFN_STRIP")
            if signed:
                command.insert(1,"-DGFN_SIGNED_CARRY")
            return command

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_compact_case import CASE
    else:
        parser = ArgumentParser(add_help=False)
        parser.add_argument("--case",choices=CASES,default="five")
        args,sys.argv[1:] = parser.parse_known_args()
        CASE = args.case
    gfn_t4.main(configuration(CASE),__doc__)
