"""Compare 142 and 141 work rounds in a single supervised, zero-balance T4 trial."""

from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
import sys

import gfn_discovery_shift_t4 as pilot
import gfn_t4


DRIVER = Path(__file__).name
SHORT_TABLE = "shift_short.inc"
UNIT = "gfn_discovery_shift_pair.cu"


def orders():
    """Reverse pairs within rounds, one permutation parity per scored half."""
    arms = "CRDX"
    groups = [[], []]
    for perm in permutations(arms):
        positions = [perm.index(arm) for arm in arms]
        if positions[0] > positions[2]:
            continue
        swaps = sum(a > b for i, a in enumerate(positions) for b in positions[i+1:])
        groups[swaps % 2].append("".join(perm))
    rows = []
    for group in groups:
        assert len(group) == 6
        for half in (group[:3], group[3:]):
            row = [item for order in half for item in (order, order[::-1])]
            rows.append("{" + ",".join(json.dumps(item) for item in row) + "}")
    return "constexpr char orders[4][6][5] = {" + ",\n".join(rows) + "};\n"


def dispatch_header(source):
    """Specialize a single kernel body with compile-time table and loop bounds."""
    from gfn_five_sources import _replace

    marker = "static_assert(sizeof(dispatch_words)==24320);"
    extra = """
#if defined(__CUDACC__) || defined(__CUDA__)
alignas(32) static __constant__ U short_words[blocks][words_per_block] =
#include "shift_short.inc"
;
static_assert(sizeof(short_words)==24320);
#endif
"""
    source = _replace(source, marker, marker + extra)
    source = _replace(source, "template<int A>\n__global__", "template<int A, bool Short>\n__global__")
    source = _replace(source, "epoch<epochs;", "epoch<(Short ? 141 : epochs);")
    return _replace(source, "const U word = dispatch_words[id][epoch];",
                    "const U word = Short ? short_words[id][epoch] : dispatch_words[id][epoch];")


def segment(source):
    """Keep the same resource checks, slice boundaries, launch dimensions and timer."""
    from gfn_five_sources import _replace

    for a in (1, 3):
        check = f"    verify(ring::pipeline<{a}>, ring::block_threads, 1, ring::shared_bytes);"
        source = _replace(source, check, "\n".join(check.replace(f"<{a}>", f"<{a},{short}>")
                                                  for short in ("false", "true")))
    source = _replace(source, "inline void enqueue(", """
enum class Path { separate, original, shortened };

inline void enqueue(""")
    assert source.count("bool cooperative)") == 3
    source = source.replace("bool cooperative)", "Path path)")
    source = source.replace("count, cooperative);", "count, path);")
    source = _replace(source, "if (!i || !cooperative)", "if (!i || path == Path::separate)")
    source = _replace(source, "if (cooperative && i+1 < count)",
                      "if (path != Path::separate && i+1 < count)")
    return _replace(source,
                    "const auto kernel = multipliers[i] == 3 ? ring::pipeline<3> : ring::pipeline<1>;",
                    """const bool triple = multipliers[i] == 3;
            const auto kernel = path == Path::shortened
                ? (triple ? ring::pipeline<3,true> : ring::pipeline<1,true>)
                : (triple ? ring::pipeline<3,false> : ring::pipeline<1,false>);""")


class Trial(pilot.Trial):
    name = "gfn-discovery-shift-pair"
    identity = {"calibration": name}
    driver = DRIVER
    success = "PASS SHIFT PAIR"
    files = (*pilot.Trial.files, DRIVER, SHORT_TABLE, UNIT)

    @classmethod
    def payload(cls):
        from gfn_discovery_shift_schedule import dispatch, initializer, order, packed, plan
        from gfn_five_sources import _replace

        data = pilot.Trial.payload()
        epochs = packed(plan(108))
        assert len(epochs) == 141
        groups, _ = order.schedule(epochs)
        assert all(times == groups[0] for times in groups)
        order.transfer(groups[0])
        data[SHORT_TABLE] = initializer(initializer(row) for row in zip(*epochs, strict=True))
        data[dispatch.HEADER] = dispatch_header(data[dispatch.HEADER])
        data[pilot.SEGMENT] = segment(data[pilot.SEGMENT])
        data["shift_schedule.h"] += orders()
        # Share the original constants, host allocation and exact two-square oracle.
        old = data[pilot.UNIT]
        support = old[:old.index("__global__ void compare(")] + old[old.index("void oracle("):old.index("void trial()")]
        support = _replace(support, "void oracle(Buffers engine)",
                           "void oracle(Buffers engine, shift_segment::Path path)")
        data[pilot.UNIT] = _replace(support, "engine,multipliers,2,true", "engine,multipliers,2,path") + "}\n"
        for name in (DRIVER, UNIT):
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
    from gfn_dither_columns_ptx import kernel_bodies

    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE+HOST)
        (folder/"cooperative_groups.h").write_text(STUB)
        run([CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
             "-nocudainc", "-nocudalib", "-fsyntax-only", UNIT], cwd=folder, check=True, timeout=30)
        # Resolve the staged unit before the original three-arm source tree.
        bodies = list(kernel_bodies(folder, f"#include <{UNIT}>\n"))
        assert len(bodies) == 10
        for a in (1, 3):
            for short in (0, 1):
                symbol = f"_ZN4ring8pipelineILi{a}ELb{short}EEE"
                body, ops = next((body, ops) for name, body, ops in bodies if name.startswith(symbol))
                assert ("short_words" in body) == bool(short)
                assert ("dispatch_words" in body) == (not short)
                assert ops["ld.const.b32"] == ops["bar.sync"] == ops["bar.warp.sync"] == 1
                assert body.count("barrier.sync 1, 512;") == 2 and body.count("barrier.sync 2, 512;") == 1
                print(a, 142-short, "PTX", sum(ops.values()))
        hashes = gfn_t4.sources(folder, Trial.files)
        print("Source manifest", sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable validation")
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
