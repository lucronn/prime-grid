"""Align the 254-output GFN carry by assigning digit i to lane i mod 256."""

from math import ceil
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np

from gfn_dither import AXES, N
from gfn_dither_columns_ptx import CARRY, RUNTIME, kernels
from gfn_five_sources import _replace

ROOT = Path(__file__).resolve().parent
HEADER = "gfn_dither_carry.cuh"

INDEX = """
static_assert(threads == 256 && payload == threads-2);
DITHER_STEP U offset(U start, U lane) {
    return (lane+2-start)&(threads-1);
}
DITHER_STEP U preceding(U lane) {
    return (lane-1)&(threads-1);
}
"""


def rotated(source):
    source = _replace(source, "struct Row {", INDEX + "\nstruct Row {")
    source = _replace(source, """    const U previous = lane ? lane-1 : 0;
    const U pos = blockIdx.x*payload+lane-2;""", """    const U start = blockIdx.x*payload;
    const U slot = offset(start,lane);
    const U previous = preceding(lane);
    const U pos = start+slot-2;""")
    return _replace(source, "if (lane<2 || pos>=size)", "if (slot<2 || pos>=size)")


def host_replay():
    # The dense path retains the old lane order for a matched comparison.
    test = (ROOT/"gfn_dither_device_test.cpp").read_text()
    begin = test.index("    for (U start=0; start<n; start+=payload)")
    end = test.index("    return result;", begin)
    test = test[:begin] + """
    for (U start=0; start<n; start+=payload) {
        const auto slot = [start](U lane) {return Paired ? offset(start,lane) : lane;};
        const auto prev = [](U lane) {return Paired ? preceding(lane) : (lane ? lane-1 : 0);};
        for (U lane=0; lane<threads; ++lane) {
            const U i = (start+slot(lane)-2)&(n-1);
            slopes[lane] = lift<Paired,A>(input.words.data(),input.parity.data(),n,i,x[lane]);
        }
        for (U lane=0; lane<threads; ++lane) {
            const U i = (start+slot(lane)-2)&(n-1);
            z[lane] = quotient<Paired,A>(x[lane],slopes[prev(lane)],i,draws[i]);
        }
        for (U lane=0; lane<threads; ++lane) {
            const U pos = start+slot(lane)-2;
            if (slot(lane)<2 || pos>=n) continue;
            emit<A>(x[lane],z[lane],z[prev(lane)],result.words.data(),result.parity.data(),n,pos);
        }
    }
""" + test[end:]
    test = _replace(test, "block_replay<first_paired,3>", "block_replay<true,3>")
    return _replace(test, "block_replay<!first_paired,1>", "block_replay<true,1>")


def check_arithmetic(directory):
    import gfn_dither_device
    import gfn_dither_export
    import gfn_dither_refresh
    import gfn_t4
    from gfn_packed_sources import adapt

    (directory/"cuda_runtime.h").write_text(RUNTIME)
    (directory/"test.cpp").write_text(host_replay())
    original = (ROOT/HEADER).read_text()
    archive = ROOT.parent/"eff-prime-search"
    for d in AXES:
        flag = f"-DPACKED_D={d}u"
        (directory/"gfn_dither_plan.h").write_text(gfn_dither_device.header(d))
        for name, source in (("baseline", original), ("rotated", rotated(original))):
            (directory/HEADER).write_text(source)
            results = list(kernels(directory, CARRY, flag))
            assert len(results) == 2
            for kernel, ops in results:
                assert ops["bar.sync"] == 2
                print(d, name, kernel.split("EE")[0], sum(ops.values()), "PTX, two barriers")

        sources = {name: (archive/name).read_text() for name in gfn_t4.QUARTET}
        adapt(sources, d)
        for name in ("quartet_radix.h", "quartet_lazy_validate.cpp"):
            (directory/name).write_text(sources[name])
        (directory/"gfn_export_plan.h").write_text(gfn_dither_export.header(d))
        (directory/"gfn_refresh_plan.h").write_text(gfn_dither_refresh.header(d))
        program = directory/"check"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             "-DDITHER_COMBINED", flag, "-I", directory, "-I", ROOT,
             "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
             directory/"test.cpp", ROOT/"gfn_dither_transform_test.cpp",
             ROOT/"gfn_dither_equivalent.cpp", directory/"quartet_lazy_validate.cpp",
             "-lgmpxx", "-lgmp", "-o", program], check=True, timeout=45)
        run([program], check=True, timeout=50)


def sectors(addresses, valid, words, width):
    # Distinct sectors within each instruction. Use -1 for a masked thread.
    groups = np.where(valid, addresses//words, -1).reshape(-1, width)
    ordered = np.sort(groups, axis=1)
    return int(np.count_nonzero(ordered[:, 0] >= 0)
               + np.count_nonzero(ordered[:, 1:] != ordered[:, :-1]))


def count(payload, rotate=False, vector=False):
    # Field instruction, field store, draw, one parity half, parity store.
    counts = np.zeros((2, 5), dtype=np.int64)
    lanes = np.arange(256)
    halo = 256-payload
    coverage = np.zeros(N, dtype=np.uint8)
    for start in range(0, N, 256*payload):
        first = np.arange(start, min(start+256*payload, N), payload)[:, None]
        origin = first-halo
        slot = (lanes-origin) % 256 if rotate else lanes
        pos = origin + slot
        index = pos % N
        live = (slot >= halo) & (pos < N)
        assert np.all(np.roll(index, 1, axis=1)[live] == (pos[live]-1) % N)
        assert np.all(np.roll(index, 2, axis=1)[live] == (pos[live]-2) % N)
        np.add.at(coverage, pos[live], 1)
        if vector:
            # A warp has eight groups g. For a given field j, lane 4g+j%4
            # writes a full 16-byte vector, covering four adjacent positions.
            assert np.all(pos[:, ::4] % 4 == 0)
            assert np.all(live.reshape(-1, 4) == live.reshape(-1, 4)[:, :1])
        if rotate:
            assert np.all(index % 256 == lanes)
        for row, width in enumerate((32, 256)):
            counts[row] += (
                11 * sectors(index, True, 8, width),
                11 * sectors(index, live, 8, width),
                sectors(index, True, 16, width),
                sectors(index//2, index % 2 == 0, 32, width),
                sectors(index, live, 32, width),
            )
    assert np.all(coverage == 1)
    totals = counts.sum(axis=1) + counts[:, 3]
    print("Layout", payload, "rotate", rotate, "vector", vector, "blocks", ceil(N/payload))
    print("Warp and block fields in/out, draws, parity half, parity out", counts.tolist())
    print("Total warp, block", totals.tolist())
    return counts, totals


def controls():
    # Faults at an internal cyclic boundary, rotated write mask, and a
    # reversed rotation that preserves coverage but loses alignment.
    lane = np.arange(256)
    origin = 254-2
    slot = (lane-origin) % 256
    pos = origin + slot
    live = slot >= 2
    clamped = np.maximum(lane-1, 0)
    assert np.count_nonzero(pos[clamped][live] != pos[live]-1) == 1
    assert np.all(pos[(lane-1) % 256][live] == pos[live]-1)
    assert np.any((slot >= 2) != (lane >= 2))
    assert np.any((origin+(lane+origin) % 256) % 256 != lane)
    for word_width in (1, 2):
        for offset in (0, -1):
            words = word_width*((lane+offset) % 256)[:, None] + np.arange(word_width)
            for group in (words % 32).reshape(-1, 32):
                assert len(set(group)) == 32
    print("Wrong predecessor, mask, rotation detected. Shared bank checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable schedule assertions")
    controls()
    _, original = count(254)
    aligned, totals = count(254, rotate=True)
    count(252, vector=True)
    count(248, vector=True)
    assert np.array_equal(aligned[0, [0, 1, 2, 4]], aligned[1, [0, 1, 2, 4]])
    assert totals[1] == original[1]
    print("Sector saving %", 100*(1-totals[0]/original[0]))
    with TemporaryDirectory() as tmp:
        check_arithmetic(Path(tmp))
