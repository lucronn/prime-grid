"""Compare the full centered column arms with one local Clang PTX frontend."""

from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_carry_center as forward
import gfn_carry_center_back as reverse
import gfn_carry_even_host as carry
import gfn_skip_bank as bank
import gfn_skip_scale_native as native
from gfn_dither_columns_ptx import kernel_bodies
from gfn_five_sources import _replace


INTRINSICS = r"""
__device__ __forceinline__ uint64_t __cvta_generic_to_global(const void* p) {
    uint64_t address;
    asm("cvta.to.global.u64 %0, %1;" : "=l"(address) : "l"(p));
    return address;
}
__device__ __forceinline__ int __all_sync(unsigned mask, int value) {
    return __nvvm_vote_all_sync(mask,value);
}
"""


def joint(point):
    data = carry.sources(point, packed=True)
    key = bank.front.LAYOUT
    data[key] = reverse.install(forward.install(data[key]))
    return data


def explicit_round(data):
    key = "gfn_oriented.cuh"
    expression = "    return S((I(x)*y+(I(1)<<31))>>32);"
    data[key] = _replace(data[key], expression, """#if defined(__CUDA_ARCH__)
    I wide;
    asm("mad.wide.s32 %0, %1, %2, %3;" : "=l"(wide) : "r"(x), "r"(y), "l"(I(1)<<31));
    return S(wide>>32);
#else
"""+expression+"""
#endif""")


def column(name, inverse, offset=""):
    return f"""
extern "C" __global__ void {name}(unsigned* dst, const unsigned* src,
        const ring::Bank* table, unsigned* flag, int tile) {{
    __shared__ int scratch[8192];
    pair_transform::detail::ring_columns<{inverse},false>(dst,src,table,{offset}scratch,flag,tile);
}}
"""


def compile_arm(folder, data):
    for key, source in data.items():
        (folder/key).write_text(source)
    runtime = native.RUNTIME+native.WARP+native.EXTRA+native.UP+native.SHUFFLE+INTRINSICS
    (folder/"cuda_runtime.h").write_text(runtime)
    (folder/"cooperative_groups.h").write_text(native.STUB)
    code = data["square.cu"].replace('"gfn_ring_kernel.cuh"', '<gfn_ring_kernel.cuh>')
    offset = "0u," if "const Bank* table, U narrow," in data[bank.front.LAYOUT] else ""
    code += column("scan_forward", "false", offset)+column("scan_inverse", "true", offset)
    records = {}
    for name, body, ops in kernel_bodies(folder, code):
        if "8pipeline" in name:
            phase = "pipeline"+name.split("ILi")[1][0]
        elif "7columns" in name:
            phase = "exit_inverse" if "ILb1E" in name else "exit_forward"
        elif "6middle" in name:
            phase = "middle"
        else:
            assert name in ("scan_forward","scan_inverse"), name
            phase = name
        assert phase not in records
        records[phase] = ops
    assert len(records) == 7
    return records


def compare(point, force):
    arms = [bank.sources("packed", point), reverse.sources(point), joint(point)]
    if force:
        for data in arms:
            explicit_round(data)
    with TemporaryDirectory() as tmp:
        base, both, even = [compile_arm(Path(tmp), data) for data in arms]
    assert base.keys() == both.keys() == even.keys()
    for phase in sorted(base):
        a, b, c = base[phase], both[phase], even[phase]
        print(point, phase, a.total(), b.total(), c.total())
        if not phase.startswith("pipeline"):
            assert b == c
        if phase in ("middle", "exit_inverse"):
            assert a == b
        for op in a.keys() | b.keys() | c.keys():
            if op.startswith(("bar.", "shfl.", "vote.", "ld.global", "st.global",
                              "ld.acquire", "st.release")):
                assert a[op] == b[op] == c[op], (phase, op, a[op], b[op], c[op])
            if op.startswith(("ld.shared.", "st.shared.")):
                assert a[op] == b[op]
        if phase.startswith("scan_") and point == "one":
            print("Added", dict(b-a), "removed", dict(a-b))
        if phase=="pipeline1" and point=="one":
            print("Carry added", dict(c-b), "removed", dict(b-c))
    print(point, "joint", bank.moved.fingerprint(arms[-1]))
    return all(both[phase].total() < base[phase].total()
               for phase in ("scan_forward", "scan_inverse"))


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--explicit", action="store_true")
    args = cli.parse_args()
    passed = compare("one", args.explicit)
    if passed or not args.explicit:
        compare("four", args.explicit)
