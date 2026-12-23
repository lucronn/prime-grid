"""Stage, compile and replay the two-group square at the two benchmark radices."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_skip_divide8_native as terminal
import gfn_skip_slope_rows as simulator
import gfn_skip_wings as wings
from gfn_dither_columns_ptx import CARRY, kernel_bodies
from gfn_dither_device import initializer
from gfn_five_sources import _replace
from gfn_pair_connected import COMPILER
from gfn_skip_scale_split import (FIELDS, FIRST, SECOND, RECIP, R, RADICES, S, S_PARTS,
                                 T, T_PARTS, center, nearest)
from gfn_skip_slope_kernel import EXTRA, RUNTIME, SHUFFLE, STUB, UP, WARP, full, ring, stage
from gfn_skip_slope_native import fingerprint


ROOT = Path(__file__).resolve().parent
POINTS = {"one": 1, "four": 4}


def row(weights):
    assert len(weights) in (5, 6) and all(abs(x) < R//2 for x in weights)
    cross = sum(weights[i]*weights[i+1] for i in range(0, len(weights)-1, 2))
    assert abs(cross) < 1 << 63
    return initializer([initializer(weights), f"{cross}LL"])


def plan(point, a):
    radix = RADICES[point]
    to_small = []
    for q, part in zip(SECOND, T_PARTS, strict=True):
        factor = R*R*pow(S*part, -1, q)
        to_small.append(row([center(factor*t, q) for t in S_PARTS]))
    to_large = []
    for q in FIRST:
        factor = a*pow(R, -1, q)
        to_large.append(row([center(factor*t, q) for t in (*T_PARTS, T)]))
    small_output = [center(a*t*pow(R, -1, q), q)
                    for t, q in zip(T_PARTS, SECOND, strict=True)]
    corrections = []
    for q in FIELDS:
        previous = center(pow(R, -1, q), q)
        current = center(-radix*previous, q)
        corrections.append(initializer([current, previous, f"{current*previous}LL"]))
    data = [initializer(FIELDS), initializer([center(-radix, q) for q in SECOND]),
            nearest(radix << 22, T), nearest(a*T << 37, radix), row(RECIP[:6]),
            row(RECIP[6:]), initializer(to_small), initializer(to_large),
            initializer(small_output), initializer(corrections)]
    return (f"template<> DITHER_STEP constexpr Plan parameters<{a}>() {{\n"
            f"    return {initializer(data)};\n}}\n")


def pipeline(original):
    first = original.index("// Slots 0 and 32")
    last = original.index("template<int A>\n__global__ void", first)
    body = (ROOT/"gfn_skip_scale_rows.cuh").read_text()
    source = original[:first]+body+"\n"+original[last:]
    source = _replace(source, "using dither_carry::Quotient;\nusing dither_carry::Slope;",
                      "using dither_carry::Residues;")
    source = _replace(source, "a.carry.hi[width+threadIdx.x/width]", "a.carry.edge[threadIdx.x/width]")
    return source.replace("edge_slope", "edge_correction")


def sources(point):
    data = terminal.sources(point)
    data[full.carry.KERNEL] = (ROOT/"gfn_skip_scale_carry.cuh").read_text()
    data[full.carry.PLAN] = plan(point, 1)+plan(point, 3)
    data[ring.HEADER] = pipeline(data[ring.HEADER])
    assert set(data) == set(ring.FILES)
    return data


def prepare(root):
    for point in POINTS:
        for label, data in (("wings", wings.sources("wings", point)), ("scaled", sources(point))):
            path = root/f"{label}_{point}"
            path.mkdir(parents=True)
            stage(path, data)
            print(path.name, fingerprint(data))


def virtual(folder, point):
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+UP+SHUFFLE)
    (folder/"cooperative_groups.h").write_text(STUB)
    for label, data in (("wings", wings.sources("wings", point)), ("scaled", sources(point))):
        stage(folder, data)
        unit = _replace(data["square.cu"], f'"{ring.HEADER}"', f"<{ring.HEADER}>")
        for name, source in (("exit", CARRY), ("pipeline", unit)):
            bodies = [ops for symbol, _, ops in kernel_bodies(folder, source)
                      if name == "exit" or symbol.startswith("_ZN4ring8pipelineILi")]
            assert len(bodies) == 2
            for ops in bodies:
                if name == "exit":
                    assert ops["bar.sync"] == 2
                else:
                    assert ops["bar.sync"] == 5 and ops["bar.warp.sync"] == 2
                    assert ops["shfl.sync.idx.b32"] == 1 and ops["shfl.sync.bfly.b32"] == 24
            print(point, label, name, "virtual instructions", [ops.total() for ops in bodies])


def host_exit(source):
    """Run one complete 256-lane block at a time, suspending every lane at both barriers."""
    start = source.index("template<bool Paired, int A>\n__global__")
    stop = source.index("template<bool Paired>\ninline void launch(", start)
    body = _replace(source[start:stop], "__global__ void __launch_bounds__(threads,4)", "Lane")
    assert body.count("__shared__ ") == body.count("__syncthreads();") == 2
    body = body.replace("__shared__ ", "static ")
    body = body.replace("__syncthreads();", "co_await std::suspend_always{};")
    body = _replace(body, " return;", " co_return;")
    return "struct { unsigned x; } blockIdx;\nnamespace dither_carry {\n"+body+"}\n"


def run_host(folder, point, task):
    data = sources(point)
    stage(folder, data)
    compiler = [*COMPILER, "-I", folder, "-I", ROOT]
    compiler[1] = "-std=c++20"
    header = Path(simulator.__file__).with_suffix(".cpp").read_text().split("namespace {")[0]
    if task == "rows":
        (folder/"row_lanes.h").write_text(simulator.host_rows(data[ring.HEADER]))
        (folder/"warp.h").write_text(header)
        compiler.append(ROOT/"gfn_skip_scale_rows.cpp")
    else:
        includes = header[:header.index("namespace pair_transform")]
        lanes = header[header.index("struct Lane {"):header.index("struct Shuffle ")]
        (folder/"exit_lanes.h").write_text(includes+lanes+host_exit(data[full.carry.KERNEL]))
        host = folder/"transform.cpp"
        host.write_text(terminal.host(True, row=True))
        compiler += ["-DDITHER_COMBINED", f"-DGFN_BASE_SHIFT={POINTS[point]}",
                     host, ROOT/"gfn_skip_scale_native.cpp", "-isystem", "/opt/homebrew/include",
                     "-L/opt/homebrew/lib", "-lgmpxx", "-lgmp"]
    binary = folder/"check"
    print(point, task, fingerprint(data))
    run([*compiler, "-o", binary], check=True, timeout=45)
    run([binary], check=True, timeout=90)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("task", choices=("rows", "connected", "virtual", "stage"))
    cli.add_argument("--dir", type=Path)
    cli.add_argument("--point", choices=POINTS)
    args = cli.parse_args()
    if args.task == "stage":
        if args.dir is None or args.point:
            cli.error("staging requires --dir and uses both inputs")
        prepare(args.dir)
    else:
        for point in ([args.point] if args.point else POINTS):
            with TemporaryDirectory() as tmp:
                if args.task == "virtual":
                    virtual(Path(tmp), point)
                else:
                    run_host(Path(tmp), point, args.task)
