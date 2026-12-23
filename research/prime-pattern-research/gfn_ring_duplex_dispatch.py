"""Preflight both cooperative launches and the matched signed replay on the host."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_projection_slices as slices
from gfn_five_sources import _replace
from gfn_ring_banks import EXTRA, RUNTIME, STUB, UNIT, WARP
from gfn_ring_duplex_t4 import KERNEL as DUPLEX_KERNEL, SEGMENT as DUPLEX_SEGMENT, configuration
from gfn_ring_sustained_t4 import KERNEL, SEGMENT


# Execute the real resource functions against a simulated T4. A successful
# opt-in must precede occupancy queries and launches for each duplex multiplier.
DEVICE = r"""
struct cudaDeviceProp {
    int major = 7, minor = 5, multiProcessorCount = 40, cooperativeLaunch = 1;
    size_t sharedMemPerBlockOptin = 65536, sharedMemPerMultiprocessor = 65536;
};
struct cudaFuncAttributes {
    int binaryVersion = 75, maxThreadsPerBlock = 1024, numRegs = 64;
    size_t localSizeBytes = 0, sharedSizeBytes = 0;
    int maxDynamicSharedSizeBytes = 0;
};
int cudaGetDevice(int*) { return 0; }
int cudaGetDeviceProperties(cudaDeviceProp*,int) { return 0; }
constexpr int cudaFuncAttributeMaxDynamicSharedMemorySize = 1;
int opted[4] = {}, queried[4] = {};

template<class Kernel>
int kernel_id(Kernel kernel) {
    const auto p = reinterpret_cast<const void*>(kernel);
    if (p==reinterpret_cast<const void*>(ring::pipeline<1>)) return 0;
    if (p==reinterpret_cast<const void*>(ring::pipeline<3>)) return 1;
    if (p==reinterpret_cast<const void*>(duplex::pipeline<1>)) return 2;
    if (p==reinterpret_cast<const void*>(duplex::pipeline<3>)) return 3;
    throw std::runtime_error("unknown kernel");
}
template<class Kernel>
int cudaFuncSetAttribute(Kernel kernel,int key,int bytes) {
    const int id = kernel_id(kernel);
    require(id>=2 && key==cudaFuncAttributeMaxDynamicSharedMemorySize && bytes==65536,"opt-in");
    opted[id] = bytes;
    return 0;
}
template<class Kernel>
int cudaFuncGetAttributes(cudaFuncAttributes* a,Kernel kernel) {
    const int id = kernel_id(kernel);
    a->sharedSizeBytes = id<2 ? 32768 : 0;
    a->maxDynamicSharedSizeBytes = opted[id];
    return 0;
}
template<class Kernel>
int cudaOccupancyMaxActiveBlocksPerMultiprocessor(int* active,Kernel kernel,int threads,int bytes) {
    const int id = kernel_id(kernel);
    require(threads==(id<2 ? 512 : 1024) && bytes==(id<2 ? 0 : 65536) &&
            bytes==opted[id],"occupancy");
    ++queried[id];
    *active = id<2 ? 2 : 1;
    return 0;
}
int cudaLaunchCooperativeKernel(const void* kernel,int blocks,int threads,void** args,int shared,void*) {
    const int id = kernel_id(kernel);
    require(blocks==(id<2 ? 76 : 38) && threads==(id<2 ? 512 : 1024),"grid");
    require(shared==opted[id] && queried[id],"launch bytes");
    const U engine = **static_cast<U**>(args[0]);
    require(engine==(id<2 ? 0u : 2u) && *static_cast<U**>(args[1])==&scratch_tag &&
            *static_cast<U**>(args[2])==&root_tag && *static_cast<U**>(args[3])==&draw_tag,"arguments");
    tape[engine] += "abAB"[id];
    return 0;
}
"""


def geometry(data):
    """Use the actual shared storage types, constants and grid expressions."""
    code = ["namespace pair_transform { constexpr int size = 1<<21; }",
            "namespace oct_carry { constexpr int size = 1<<21, fields = 11; }"]
    for name, space in ((KERNEL, "ring"), (DUPLEX_KERNEL, "duplex")):
        source = data[name]
        code.append(f"namespace {space} {{")
        code.append("using S = int32_t; using I = int64_t;")
        code.append(source[source.index("constexpr int threads"):source.index("__device__")])
        if space == "duplex":
            start = source.index("constexpr int block_threads")
            code.append(source[start:source.index("template<int A>", start)])
        code.append("template<int A> void pipeline() {} }")
    code.append("static_assert(ring::scratch_words==540672 && duplex::scratch_words==360448);")
    return "\n".join(code)


def recorder(data):
    """Keep the setup, both slice bodies, snapshot copies and four-way replay."""
    prefix = slices.RECORDER.split("namespace ring {")[0]
    prefix = _replace(prefix, "struct Signed {", "U scratch_tag, root_tag, draw_tag;\nstruct Signed {")
    prefix = _replace(prefix, "*roots = nullptr, *draws = nullptr", "*roots = &root_tag, *draws = &draw_tag")
    exits = slices.RECORDER[slices.RECORDER.index("namespace oct_carry {"):]
    common = data["gfn_pair_common.cuh"]
    start = common.rindex("template", 0, common.index("void resource("))
    device = [prefix, geometry(data), DEVICE, exits, common[start:common.index("struct Block {")]]
    for name in (SEGMENT, DUPLEX_SEGMENT):
        device.append(data[name].split("double ")[0])

    phase = _replace(slices.PHASE, "vector{2}", "vector{2,0}")
    phase = _replace(phase, "U* scratch = nullptr;", "U* scratch = &scratch_tag;")
    checks = _replace(slices.CHECKS, "short_ring_slice", "duplex_slice")
    checks = checks.replace("invoke(engine,nullptr,", "invoke(engine,&scratch_tag,")
    checks = _replace(checks, "    direct();", """    ring_resources();
    duplex_resources();
    for (int count : queried) require(count>0,"unchecked occupancy");
    direct();""")
    checks = _replace(checks, 'before[0]!=before[2] && after[0]!=after[2],"ambiguous tags"',
                      'before[0]==before[2] && after[0]==after[2],"signed endpoints"')
    # The existing recorder removes only the CUDA launch punctuation from
    # the two slice functions, preserving their actual launch arguments.
    code = slices.recorder({**data, slices.SHORT_SEGMENT: data[DUPLEX_SEGMENT]})
    code = _replace(code, slices.RECORDER, "\n".join(device))
    code = _replace(code, slices.PHASE, phase)
    return _replace(code, slices.CHECKS, checks)


def syntax(data, folder, flags):
    for name, source in data.items():
        (folder/name).write_text(source)
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    (folder/"cooperative_groups.h").write_text(STUB)
    source = UNIT+UNIT.replace(KERNEL, DUPLEX_KERNEL).replace("ring::", "duplex::")
    run(["/opt/homebrew/opt/llvm@22/bin/clang++", "-std=c++17", "-I", folder,
         "-x", "cuda", "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib",
         "-fsyntax-only", *flags, "-"], input=source, text=True, check=True, timeout=15)


def check_rows(point, lines, reverse):
    slices.check_rows(point, lines)
    assert [s for s in lines if s.startswith("KERNEL ")] == [
        "KERNEL 10 64 0 32768 2", "KERNEL 11 64 0 32768 2",
        "KERNEL 12 64 0 65536 1", "KERNEL 13 64 0 65536 1",
    ]
    expected = [(round_id, phase) for phase in (0, 1) for round_id in range(20)]
    assert [s for s in lines if s.startswith("MATCH ")] == [
        f"MATCH {round_id} {phase}" for round_id, phase in expected
    ]
    crossed = []
    for round_id, phase in expected:
        first = round_id//2 + 2*(round_id%2) + phase + reverse
        direction = -1 if phase ^ reverse else 1
        for part in range(12):
            crossed.append((part, (first+direction*part)%4))
    assert [tuple(map(int, s.split()[1:3])) for s in lines if s.startswith("CROSS ")] == crossed


def check_point(point, folder):
    trial = configuration(point)
    data = trial.payload()
    variants = data[slices.VARIANTS]
    assert "U* scratch = allocate<U>(ring::scratch_words);" in variants
    for phase in ("plain", "mixed"):
        assert f"check(cudaFree({phase}.scratch));" in variants
    assert "ring_resources();" in variants and "duplex_resources();" in variants
    assert "pair_transform::oct_detail::column_phase" in data[DUPLEX_KERNEL]
    for name in (KERNEL, DUPLEX_KERNEL):
        assert "oct_carry::lift" in data[name]
    assert "four_way(current,Block(phase,3)" in data["gfn_warp_soak.cuh"]
    assert data["gfn_warp_soak.cuh"].count("if (block==3) copy_image(") == 2
    flags = [f for f in trial.build("g++-13", False) if f.startswith("-D")]
    reverse = next(int(f.split("=")[1]) for f in flags if f.startswith("-DDITHER_REVERSE="))
    syntax(data, folder, flags)
    (folder/"gfn_warp_sensor.cuh").write_text("")
    binary = folder/"dispatch"
    mutations = [
        (slices.TRIAL, "reverse,block==3", "reverse,false", "block schedule"),
        (DUPLEX_SEGMENT, "multipliers[count-1]", "multipliers[0]", "direct schedule"),
        (DUPLEX_SEGMENT, "oct_carry::launch", "short_carry::launch", "compact exit"),
        (DUPLEX_SEGMENT, "cudaFuncAttributeMaxDynamicSharedMemorySize,bytes_needed",
         "cudaFuncAttributeMaxDynamicSharedMemorySize,0", "opt-in"),
        (DUPLEX_SEGMENT, "&active,kernel,threads,bytes_needed", "&active,kernel,threads,0", "occupancy"),
        (DUPLEX_SEGMENT, "args,duplex::shared_bytes,nullptr", "args,0,nullptr", "launch bytes"),
        (SEGMENT, "args,0,nullptr", "args,65536,nullptr", "launch bytes"),
        (slices.CROSS, "current.vector.input,current.duplicate.input,current.octet.input",
         "current.paired.input,current.duplicate.input,current.octet.input", "cross-engine mismatch"),
    ]
    for name, old, new, error in [(None, None, None, ""), *mutations]:
        fresh = data.copy()
        if name:
            fresh[name] = _replace(data[name], old, new)
        for header in (slices.TRIAL, slices.CROSS):
            (folder/header).write_text(fresh[header])
        run(["clang++", "-std=c++17", *flags, "-x", "c++", "-", "-o", binary],
            input=recorder(fresh), cwd=folder, text=True, check=True, timeout=15)
        result = run([binary], text=True, capture_output=True, timeout=5)
        assert result.returncode == int(bool(error)) and result.stderr.strip() == error, result.stderr
        if not error:
            check_rows(point, result.stdout.splitlines(), reverse)
    print(point, "4 resource checks, 48 direct schedules, 4 invalid inputs, 8 setup blocks,",
          "40 replays,", len(mutations), "mutations rejected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable replay assertions")
    with TemporaryDirectory() as tmp:
        for point in ("four", "one"):
            check_point(point, Path(tmp))
