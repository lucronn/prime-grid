"""Compare three shifted middle kernels in one matched, supervised free T4 trial."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import gfn_discovery_shift_t4 as pilot
import gfn_t4

DRIVER = Path(__file__).name
UNIT = "gfn_discovery_middle_trial.cu"


def combined(source):
    """Specialize only the middle kernels, reusing one bank, columns and dispatch table."""
    from gfn_discovery_middle_seven import variant
    from gfn_five_sources import _replace

    parts = []
    for arm, form in (("mixed", "fixed_mixed"), ("padded", "row_fixed_mixed")):
        layout = variant(source, form)

        def section(first, last):
            start = layout.index(first)
            return layout[start:layout.index(last, start)]

        terminal = section("PAIR_INLINE S center7", "PAIR_INLINE int column_lane")
        run = section("template<bool Inverse, int Levels, int Base>\nPAIR_INLINE void run",
                      "template<bool Inverse>\nPAIR_INLINE ColumnWords exchange")
        transpose = ""
        if arm == "padded":
            transpose = section("struct ScalarSlot", "template<int Stride>\nPAIR_INLINE int column_slot")
            transpose += section("template<int From, int To>\nPAIR_INLINE void reorder",
                                 "template<bool Inverse>\n__global__")
        kernel = section("__global__ void __launch_bounds__(256,3) middle", "#endif")
        if arm == "padded":
            # TileWord is declared in detail, so qualify calls to suppress ADL.
            kernel = kernel.replace("    reorder<", "    padded::reorder<")
            transpose = transpose.replace("    store_middle<", "    padded::store_middle<")
            transpose = transpose.replace("    load_middle<", "    padded::load_middle<")
        parts.append(f"namespace {arm} {{\nusing namespace detail;\n"
                     +terminal+run+transpose+kernel+f"}} // namespace {arm}\n")
    end = "} // namespace detail"
    return _replace(source, end, end+"\n#if defined(__CUDACC__) || defined(__CUDA__)\n"
                    +"".join(parts)+"#endif")


def segment(source):
    from gfn_five_sources import _replace

    middle = "    verify(kernels::middle, 256, 3, 0);"
    source = _replace(source, middle, middle+"""
    verify(pair_transform::mixed::middle, 256, 3, 0);
    verify(pair_transform::padded::middle, 256, 3, 0);""")
    source = _replace(source, "// Both arms consume", "enum class Path { original, mixed, padded };\n\n// All arms consume")
    assert source.count("bool cooperative)") == 3 and source.count("count, cooperative);") == 2
    source = source.replace("bool cooperative)", "Path path)").replace("count, cooperative);", "count, path);")
    source = _replace(source, "if (!i || !cooperative)", "if (!i)")
    source = _replace(source, "if (cooperative && i+1 < count)", "if (i+1 < count)")
    return _replace(source, "        kernels::middle<<<rows, 256>>>(engine.work, engine.roots);",
                    """        switch (path) {
            case Path::original:
                kernels::middle<<<rows, 256>>>(engine.work, engine.roots);
                break;
            case Path::mixed:
                pair_transform::mixed::middle<<<rows, 256>>>(engine.work, engine.roots);
                break;
            case Path::padded:
                pair_transform::padded::middle<<<rows, 256>>>(engine.work, engine.roots);
                break;
            default: throw std::invalid_argument("unknown middle");
        }""")


def schedule_unit(source):
    """Keep the four-arm schedule, matching logical arms after each rotation."""
    from gfn_five_sources import _replace

    source = '#include "gfn_discovery_middle_equal.cuh"\n'+source
    for before, after in (
        ("Path::separate, Path::original, Path::separate, Path::shortened",
         "Path::original, Path::mixed, Path::original, Path::padded"),
        ("{Path::original, Path::shortened}", "{Path::original, Path::mixed, Path::padded}"),
        ("U(c[i]!=r[i]) | (U(c[i]!=d[i])<<1) | (U(c[i]!=x[i])<<2)",
         "middle_equal::compare_digit(c,r,d,x,i,length)"),
        ("const auto match = [&](U expected)", "const auto match = [&](U expected, int offset=0)"),
        ("compare<<<words/256,256>>>(image[0], image[1], image[2], image[3], alarm);",
         """compare<<<length/256,256>>>(image[offset%4], image[(offset+1)%4],
                                    image[(offset+2)%4], image[(offset+3)%4], alarm);"""),
        ("                match(0);\n                check(cudaMemcpy(start[phase], image[round%4]",
         "                match(0, round);\n                check(cudaMemcpy(start[phase], image[round%4]"),
        ("damage(image[0], 7);", "damage(image[0], 3);"),
        ("damage(image[1]+4096, 1);", "damage(image[1]+4096, 5);"),
        ("PASS SHIFT PAIR", Trial.success),
    ):
        source = _replace(source, before, after)
    return source


class Trial(pilot.Trial):
    name = "gfn-discovery-middle"
    identity = {"calibration": name}
    driver = DRIVER
    success = "PASS MATCHED MIDDLE"
    files = (*pilot.Trial.files, DRIVER, UNIT, "gfn_discovery_middle_equal.cuh", "middle_basis.inc")

    @staticmethod
    def payload():
        import gfn_discovery_middle_equal as equal
        import gfn_discovery_shift_pair as pair
        from gfn_discovery_shift_slice import LAYOUT
        from gfn_five_sources import _replace

        data = pilot.Trial.payload()
        data[LAYOUT] = combined(data[LAYOUT])
        data[pilot.SEGMENT] = segment(data[pilot.SEGMENT])
        data["shift_schedule.h"] += pair.orders()
        old = data[pilot.UNIT]
        support = old[:old.index("__global__ void compare(")] + old[old.index("void oracle("):old.index("void trial()")]
        support = _replace(support, "void oracle(Buffers engine)",
                           "void oracle(Buffers engine, shift_segment::Path path)")
        data[pilot.UNIT] = _replace(support, "engine,multipliers,2,true", "engine,multipliers,2,path") + "}\n"
        data[UNIT] = schedule_unit((gfn_t4.DIR/pair.UNIT).read_text())
        data[equal.BASIS] = equal.basis(equal.short.ShortPlan(equal.short.HIGH, 1, raw=True))
        for name in (DRIVER, equal.HEADER):
            data[name] = (gfn_t4.DIR/name).read_text()
        return data

    @staticmethod
    def build(compiler, local_gmp):
        command = pilot.Trial.build(compiler, local_gmp)
        command[command.index(pilot.UNIT)] = UNIT
        return command


def preflight():
    from subprocess import run
    from tempfile import TemporaryDirectory
    from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, STUB, WARP
    from gfn_discovery_middle_seven import LAYOUT, variant
    from gfn_discovery_shift_receipt import exponent_head
    from gfn_discovery_shift_slice import sources
    from gfn_dither_columns_ptx import kernel_bodies

    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    assert f'"{exponent_head()}"' in data["shift_schedule.h"]
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE+HOST)
        (folder/"cooperative_groups.h").write_text(STUB)
        run([CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
             "-nocudainc", "-nocudalib", "-fsyntax-only", UNIT], cwd=folder, check=True, timeout=30)
        hashes = gfn_t4.sources(folder, Trial.files)
        bodies = {name: ops for name, _, ops in kernel_bodies(folder, f"#include <{UNIT}>\n")}
        assert len(bodies) == 10
        reference = sources("high")
        original = reference[LAYOUT]
        (folder/"square.cu").write_text(reference["square.cu"])
        for namespace, form in (("detail", "original"), ("mixed", "fixed_mixed"), ("padded", "row_fixed_mixed")):
            (folder/LAYOUT).write_text(variant(original, form))
            standalone = {name: ops for name, _, ops in kernel_bodies(folder, "#include <square.cu>\n")}
            assert len(standalone) == 7
            for name, ops in standalone.items():
                key = name.replace("6detail6middle", f"{len(namespace)}{namespace}6middle")
                assert ops == bodies[key], (key, ops-bodies[key], bodies[key]-ops)
                if "middle" in name:
                    print(namespace, "PTX", sum(ops.values()), "barriers", ops["bar.sync"], ops["bar.warp.sync"])
        print("Source manifest", sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable numerical checks")
    args = sys.argv[1:]
    if not args:
        preflight()
    elif args == ["--run"]:
        from gfn_inverse_t4 import run_free

        run_free(Trial)
    else:
        gfn_t4.require(not any("--run".startswith(arg) for arg in args if arg.startswith("--")),
                       "use --run alone for one supervised free trial")
        gfn_t4.main(Trial, __doc__)
