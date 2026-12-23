"""Preflight the actual pinned trial bundles, independent schedule and dual CUDA paths."""

from argparse import ArgumentParser
import json
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

from gfn_dither_columns_ptx import kernel_bodies
from gfn_five_sources import _replace
from gfn_floor_interval_replay import parser, split_parser
from gfn_floor_interval_t4 import CROSS, SEGMENT, gfn_t4
from gfn_ring_banks import EXTRA, RUNTIME, STUB, WARP
from gfn_ring_stream_preflight import HOST


CLANG = "/opt/homebrew/opt/llvm@22/bin/clang++"
DECLARATIONS = r"""
int cudaDeviceSynchronize();
template<class T> __device__ T min(T a,T b) {return a<b ? a : b;}
template<class T> int cudaMalloc(T** ptr,size_t count);
template<class T> int cudaMemcpyToSymbol(T& symbol,const void* src,size_t count);
__host__ __device__ inline uint2 make_uint2(unsigned x,unsigned y) { return {x,y}; }
"""

# Run the packaged worker import chain without the project path or installed modules.
ISOLATED = r"""
import json, sys
sys.path.insert(0, ".")
from gfn_dither_case import POINT
from importlib import import_module
trial = import_module(sys.argv[1]).configuration(POINT)
print(json.dumps([trial.identity, trial.files, trial.build("g++-13",False),
                  trial.build("g++-13",True), trial.success, trial.window]))
"""


def package(point, folder, split=False):
    reader = split_parser if split else parser
    trial = reader.configuration(point)
    data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
    assert len(data) == len(trial.files) == 64+int(split)
    for name, content in data.items():
        (folder/name).write_text(content)
    child = run([sys.executable, "-I", "-B", "-S", "-c", ISOLATED, Path(trial.driver).stem], text=True,
                cwd=folder, capture_output=True, timeout=10)
    assert child.returncode == 0, child.stderr
    assert json.loads(child.stdout) == [trial.identity, list(trial.files), trial.build("g++-13",False),
                                        trial.build("g++-13",True), trial.success, trial.window]
    bits = reader.check_sources(point, folder, gfn_t4.sources(folder, trial.files))
    assert len(bits) == 3197
    flags = [flag for flag in trial.build("g++-13", False) if flag.startswith("-D")]
    return data, flags, bits


def compile_trial(folder, flags):
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+HOST+DECLARATIONS)
    (folder/"cooperative_groups.h").write_text(STUB)
    (folder/"sys").mkdir()
    (folder/"sys/random.h").write_text("long getrandom(void*,size_t,unsigned);\n")
    run([CLANG, "-std=c++17", "-I", folder, "-x", "cuda", "--cuda-gpu-arch=sm_75",
         "-nocudainc", "-nocudalib", "-fsyntax-only", *flags, "gfn_pair_trial.cu"],
        cwd=folder, check=True, timeout=30)
    run(["clang++", "-std=c++17", "-isystem", "/opt/homebrew/include", "-c", *flags,
         "quartet_validate.cpp", "quartet_lazy_validate.cpp", "gfn_dither_equivalent.cpp"],
        cwd=folder, check=True, timeout=25)
    print("Full sm_75 host and device syntax, three C++ validators passed")


def compiled_kernels(folder, flags, split=False):
    # Angle brackets select the packaged trial ahead of the source-tree template.
    source = "#include <gfn_pair_trial.cu>\n"
    symbols = {name: (body, ops) for name, body, ops in kernel_bodies(folder, source, *flags)}
    assert len(symbols) == 50
    counts = []
    for _, _, prefix in parser.KERNELS:
        (body, kernel), = [value for name, value in symbols.items() if name.startswith("_ZN"+prefix)]
        counts.append(sum(kernel.values()))
        if "pipeline" in prefix:
            dynamic = split and "floor_ring" in prefix
            assert kernel["bar.warp.sync"] == 1 and kernel["bar.sync"] == (1 if dynamic else 7)
            if dynamic:
                assert all(body.count(f"barrier.sync {k}, {n};")==3 for k,n in ((1,512),(2,512),(3,256)))
    assert counts[5:12] == [1039, 1022, 2382, 770, 770, 4325, 4325], counts
    expected = 3842 if split else 4139
    assert counts[12:] == [1039, 1015, 2382, 726, 726, expected, expected], counts
    print("50 virtual kernels, counts for the 19 reported by the trial", counts)


def dispatch(data, folder, flags, bits, split=False):
    # Retain the same host code for the initial slices and all replays.
    common = data["gfn_pair_common.cuh"]
    block = common[common.index("struct Block {"):common.index("double draw_table(")]
    segment = data[SEGMENT]
    ordinary = segment[segment.index("double ring_slice("):].split("\n}",1)[0]+"\n}\n"
    revised = segment[segment.index("double floor_slice("):].split("\n}",1)[0]+"\n}\n"
    slices = ordinary+revised
    assert slices.count("<<<grid,512>>>")==4 and slices.count("<<<dim3(")==2
    slices = slices.replace("<<<grid,512>>>", "").replace("<<<dim3(512,pair_transform::fields),256>>>", "")
    (folder/"compiled_slices.h").write_text(block+slices)
    soak = data["gfn_warp_soak.cuh"]
    compare = """
void check_image(SoakImage a,SoakImage b,U*,const char* msg) {
    require(*a.octet==*b.octet && *a.paired==*b.paired && *a.vector==*b.vector,msg);
}
"""
    assert f'#include "{CROSS}"' in soak
    (folder/"compiled_soak.h").write_text(soak[:soak.index("__global__ void compare_images")]+compare+
                                          soak[soak.index("void copy_image("):])
    # Include the probe's interval body with a local sensor in place of NVML.
    (folder/"gfn_warp_sensor.cuh").write_text("")
    fixture = Path(__file__).with_name("gfn_floor_interval_dispatch.cpp").read_text()
    source = _replace(fixture, "ECHO_MIXED_BITS", f'"{bits[29:29+1584]}"')
    run(["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-fsanitize=undefined",
         "-fno-sanitize-recover=all", f"-DTEST_SPLIT={int(split)}", *flags, "-x", "c++", "-", "-o", "dispatch"],
        cwd=folder, input=source, text=True, check=True, timeout=20)
    binary = folder/"dispatch"
    result = run([binary], cwd=folder, text=True, capture_output=True, timeout=10)
    assert not result.returncode, result.stderr
    records = [row for row in result.stdout.splitlines()
               if row.startswith(("SENSOR", "REPLAY", "INTERVAL", "MATCH"))]
    expected = []
    reverse = int(next(v for v in flags if v.startswith("-DDITHER_REVERSE=")).split("=")[1])
    for index in range(12):
        for j in range(2):
            phase = j^(index&1)^reverse
            n = 1537 if phase else 1584
            triples = 0 if phase else bits[29:29+1584].count("1")
            first = ((index if index<4 else index-4).bit_count()&1)^phase^(1-reverse)
            expected.extend((f"SENSOR {index} {phase}", f"REPLAY {index} {phase} {n} {triples}",
                             f"INTERVAL {first} {n} {n:.7f} {n:.7f}", f"MATCH {index} {phase}"))
    assert records == expected
    for fault, message in (("bank", "wrong column bank"), ("reference", "wrong continuous value"),
                           ("restore", "interval restore failed"), ("repeat", "continuous interval mismatch")):
        bad = run([binary, fault], cwd=folder, text=True, capture_output=True, timeout=10)
        assert bad.returncode == 1 and bad.stderr.strip() == message, bad.stderr
    print("48 checked visits, 49,936 scored dispatches, four fault controls passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable interval checks")
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("--split", action="store_true", help="check the combined weighted split trial")
    args = cli.parse_args()
    for point in ("one", "four"):
        with TemporaryDirectory() as temp:
            directory = Path(temp)
            data, flags, bits = package(point, directory, args.split)
            compile_trial(directory, flags)
            compiled_kernels(directory, flags, args.split)
            dispatch(data, directory, flags, bits, args.split)
