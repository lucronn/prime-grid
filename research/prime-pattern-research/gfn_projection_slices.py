"""Build matched cooperative slices in memory and record their host dispatch locally."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace
from gfn_grid_t4 import CASES
from gfn_ring_banks import EXTRA, RUNTIME, STUB, UNIT, WARP
from gfn_ring_sustained_t4 import KERNEL, SEGMENT, configuration
from gfn_scale_projection_ring import slim, stage_compact


SHORT_KERNEL = "gfn_short_ring_kernel.cuh"
SHORT_SEGMENT = "gfn_short_ring_segment.cuh"
TRIAL = "gfn_warp_trial.cuh"
CROSS = "gfn_warp_cross.cuh"
VARIANTS = "gfn_warp_variants.cuh"


def setup(source):
    source = _replace(source, "timed_slices(plan,reverse);", "timed_slices(plan,reverse,block==3);")
    source = _replace(source, "bool reverse, int round=0", "bool reverse, bool split, int round=0")
    source = _replace(source, "            double times[3] = {};", """            // The saved block must use exactly the replay boundary positions.
            const auto measure_ring = [&](auto slice_fn, Signed& engine) {
                const U* first = plan.multiplier+start;
                if (!split) return slice_fn(engine,scratch,first,count);
                const int half = count/2;
                require(2*half==count,"unequal reference halves");
                const double left = slice_fn(engine,scratch,first,half);
                const double right = slice_fn(engine,scratch,first+half,half);
                return (left+right)/2;
            };
            double times[3] = {};""")
    source = _replace(source, "measure_slice(octet)", "measure_ring(ring_slice,octet)")
    return _replace(source, "ring_slice(vector,scratch,plan.multiplier+start,count)",
                    "measure_ring(short_ring_slice,vector)")


def payload(point):
    shift, d, _ = CASES[point]
    data = configuration(point).payload()
    original = data[KERNEL]
    stage_compact(data, d, shift)
    data[SHORT_KERNEL] = slim(data[KERNEL], False).replace("namespace ring", "namespace short_ring")
    data[KERNEL] = original
    segment = data[SEGMENT].replace("ring::", "short_ring::")
    segment = _replace(segment, "void ring_resources()", "void short_ring_resources()")
    segment = _replace(segment, "double ring_slice(", "double short_ring_slice(")
    segment = _replace(segment, "resource(10,", "resource(12,")
    data[SHORT_SEGMENT] = _replace(segment, "resource(11,", "resource(13,")
    unit = "gfn_pair_trial.cu"
    for first, second in ((KERNEL, SHORT_KERNEL), (SEGMENT, SHORT_SEGMENT)):
        include = f'#include "{first}"'
        data[unit] = _replace(data[unit], include, include+f'\n#include "{second}"')
    data[unit] = _replace(data[unit], "PASS RING SUSTAINED", "PASS PROJECTION SLICES")
    data[VARIANTS] = _replace(data[VARIANTS], "    ring_resources();", """    ring_resources();
    short_ring_resources();
    static_assert(ring::scratch_words==short_ring::scratch_words);""")
    data[TRIAL] = setup(data[TRIAL])
    cross = _replace(data[CROSS], "ring_slice(current.vector", "short_ring_slice(current.vector")
    cross = _replace(cross, "measure(current.octet)",
                     "ring_slice(current.octet,current.scratch,plan.multiplier+part*count,count)")
    # The two signed engines may choose different representatives of one residue.
    data[CROSS] = _replace(cross, "current.vector.input,current.duplicate.input,current.octet.input",
                           "current.octet.input,current.duplicate.input,current.vector.input")
    return data


# Keep the generated C++ dispatch bodies. Replace CUDA launches by tagged calls.
RECORDER = r"""
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
using U = unsigned;
constexpr int bytes = sizeof(U), cudaMemcpyDeviceToDevice = 0;
void require(bool ok, const char* msg) { if (!ok) throw std::runtime_error(msg); }
void check(int status) { require(!status,"launch failure"); }
int cudaGetLastError() { return 0; }
int cudaMemcpy(U* dst,const U* src,int n,int) { std::memcpy(dst,src,n); return 0; }
struct dim3 { dim3(int,int) {} };
struct Boundary { U* alarm = nullptr; };
template<class F> double elapsed(F body,int n) { body(); return n; }
std::string tape[5];
struct Signed {
    U tag;
    U value = tag;
    U *input = &value, *work = &tag, *roots = nullptr, *draws = nullptr;
    void step(U m) { tape[tag] += char('0'+m); *input = 31*(*input)+m; }
};
namespace pair_transform {
constexpr int fields = 11;
namespace oct_detail {
template<bool Inverse> void columns(U* work,U*,U*) { tape[*work] += Inverse ? 'I' : 'F'; }
void middle(U* work,U*) { tape[*work] += 'M'; }
}}
namespace ring {
constexpr int blocks = 76, threads = 512;
template<int A> void pipeline() {}
}
namespace short_ring {
constexpr int blocks = 76, threads = 512;
template<int A> void pipeline() {}
}
int cudaLaunchCooperativeKernel(const void* kernel,int blocks,int threads,void** args,int,void*) {
    require(blocks==76 && threads==512,"grid");
    U id = **static_cast<U**>(args[0]);
    if (kernel==reinterpret_cast<const void*>(ring::pipeline<1>)) tape[id] += 'a';
    else if (kernel==reinterpret_cast<const void*>(ring::pipeline<3>)) tape[id] += 'b';
    else if (kernel==reinterpret_cast<const void*>(short_ring::pipeline<1>)) tape[id] += 'A';
    else if (kernel==reinterpret_cast<const void*>(short_ring::pipeline<3>)) tape[id] += 'B';
    else return 1;
    return 0;
}
namespace oct_carry {
template<bool> void launch(U* work,U*,U*,U* input,U*,U m) {
    tape[*work] += char('0'+m);
    *input = 31*(*input)+m;
}}
namespace short_carry {
template<bool> void launch(U*,U*,U*,U*,U*,U) { throw std::runtime_error("compact exit"); }
}
"""


PHASE = r"""
struct Phase {
    Signed octet{0}, paired{1}, vector{2}, duplicate{3,1}, six{4};
    U* scratch = nullptr;
    void audit(Boundary&,int,int) { require(tape[1]==tape[4],"six and paired disagree"); }
    #include "gfn_warp_trial.cuh"
};
"""


CHECKS = r"""
void check_image(SoakImage actual,SoakImage expected,U*,const char* msg) {
    require(*actual.octet==*expected.octet && *actual.vector==*expected.vector &&
            *actual.paired==*expected.paired,msg);
}
#include "gfn_warp_cross.cuh"

std::string expected(const U* m,int count,int parts,bool compact) {
    std::string events;
    const int width = count/parts;
    for (int i=0; i<count; i++) {
        if (i%width==0) events += 'F';
        events += 'M';
        if ((i+1)%width==0) {
            events += 'I';
            events += char('0'+m[i]);
        } else events += (compact ? "AB" : "ab")[m[i]==3];
    }
    return events;
}

void direct() {
    for (int id : {0,2}) {
        Signed engine{U(id)};
        auto invoke = id ? short_ring_slice : ring_slice;
        for (int count : {1,2,32,33,64,66}) for (int pattern=0; pattern<4; pattern++) {
            U m[66];
            for (int i=0; i<count; i++) m[i] = 1+2*((pattern+(pattern>1 ? i : 0))%2);
            tape[id].clear();
            invoke(engine,nullptr,m,count);
            require(tape[id]==expected(m,count,1,id==2),"direct schedule");
        }
        U invalid[] = {1,5,3};
        for (int count : {0,3}) {
            tape[id].clear();
            try { invoke(engine,nullptr,invalid,count); }
            catch (const std::runtime_error&) {
                require(tape[id].empty(),"failed after launching");
                continue;
            }
            throw std::runtime_error("accepted invalid input");
        }
    }
}

void check_plan(const Block& plan,int parts,bool replay) {
    for (int id : {0,2})
        require(tape[id]==expected(plan.multiplier,plan.count,parts,id==2),"block schedule");
    std::string ordinary;
    for (int i=0; i<plan.count; i++) ordinary += char('0'+plan.multiplier[i]);
    require(tape[1]==ordinary && tape[replay ? 3 : 4]==ordinary,"paired schedule");
    for (auto& stream : tape) stream.clear();
}

int main() try {
    direct();
    Boundary boundary;
    for (int p=0; p<2; p++) {
        Phase phase;
        U before[3], after[3];
        SoakImage start{before,before+1,before+2}, finish{after,after+1,after+2};
        for (int block=0; block<4; block++) {
            if (block==3) copy_image(start,live_image(phase));
            phase.measure(boundary,p,block);
            check_plan(Block(p,block),block==3 ? 12 : 6,false);
        }
        copy_image(finish,live_image(phase));
        require(before[0]!=before[2] && after[0]!=after[2],"ambiguous tags");
        for (int round=0; round<20; round++) {
            Block plan(p,3);
            four_way(phase,plan,boundary,start,finish,round,p);
            check_plan(plan,12,true);
        }
    }
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr,"%s\n",e.what());
    return 1;
}
"""


def recorder(data):
    common = data["gfn_pair_common.cuh"]
    block = common[common.index("struct Block {"):common.index("double draw_table(")]
    soak = data["gfn_warp_soak.cuh"]
    image = soak[soak.index("struct SoakImage"):soak.index("__global__ void compare_images")]
    copy = soak[soak.index("void copy_image"):soak.index('#include "gfn_warp_cross.cuh"')]
    slices = []
    for name in (SEGMENT, SHORT_SEGMENT):
        source = data[name]
        body = source[source.index("double "):]
        assert body.count("<<<grid,512>>>") == 2
        body = body.replace("<<<grid,512>>>", "")
        slices.append(_replace(body, "<<<dim3(512,pair_transform::fields),256>>>", ""))
    return "\n".join([RECORDER, data["gfn_export_schedule.h"], block, *slices, PHASE,
                      image, copy, CHECKS])


def syntax(data, folder, flags):
    """Check that both kernels and private constants can coexist in one unit."""
    for name, source in data.items():
        (folder/name).write_text(source)
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    (folder/"cooperative_groups.h").write_text(STUB)
    source = UNIT+UNIT.replace(KERNEL, SHORT_KERNEL).replace("ring::", "short_ring::")
    run(["/opt/homebrew/opt/llvm@22/bin/clang++", "-std=c++17", "-I", folder,
         "-x", "cuda", "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib",
         "-fsyntax-only", *flags, "-"], input=source, text=True, check=True, timeout=15)


def check_rows(point, lines):
    for label, count in (("BLOCK", 8), ("SLICE", 48), ("REPLAY", 40),
                         ("CROSS", 480), ("MATCH", 40)):
        assert sum(row.startswith(label+" ") for row in lines) == count
    mixed = {"four": [197, 202, 196, 201], "one": [183, 208, 196, 197]}[point]
    for row in lines:
        label, *fields = row.split()
        if label == "BLOCK":
            phase, block, count, triples = map(int, fields[:4])
            assert count == (384 if phase else 396)
            assert triples == (0 if phase else mixed[block])
        elif label == "SLICE":
            # The fake timer returns the call length. Each setup half contributes equally.
            width = count//6
            ring = width//2 if block == 3 else width
            assert list(map(float, fields[2:])) == [width, ring, width, ring]
        elif label == "CROSS":
            assert list(map(float, fields[2:])) == [count//12]*5


def check_point(point, folder):
    data = payload(point)
    variants = data[VARIANTS]
    assert "short_carry::lift" in data[SHORT_KERNEL] and "oct_carry::lift" in data[KERNEL]
    assert "b.reference.read(six);" in variants and "verify_equivalent(" in data["gfn_pair_trial.cu"]
    assert "return in_range(u,v) && check_image<N>" in data["gfn_pair_export.cuh"]
    for arm in ("octet", "paired", "vector"):
        assert f"{arm}.audit(b)" in variants and f"refresh({arm})" in variants
    assert "four_way(current,Block(phase,3)" in data["gfn_warp_soak.cuh"]
    assert data["gfn_warp_soak.cuh"].count("if (block==3) copy_image(") == 2
    flags = [f for f in configuration(point).build("g++-13", False) if f.startswith("-D")]
    syntax(data, folder, flags)
    (folder/"gfn_warp_sensor.cuh").write_text("")
    reverse = next(flag for flag in flags if flag.startswith("-DDITHER_REVERSE="))
    binary = folder/"dispatch"
    mutations = [
        (TRIAL, "reverse,block==3", "reverse,false", "block schedule"),
        (SHORT_SEGMENT, "multipliers[count-1]", "multipliers[0]", "direct schedule"),
        (SHORT_SEGMENT, "oct_carry::launch", "short_carry::launch", "compact exit"),
        (CROSS, "current.octet.input,current.duplicate.input,current.vector.input",
         "current.vector.input,current.duplicate.input,current.octet.input", "cross-engine mismatch"),
    ]
    for name, old, new, error in [(None, None, None, ""), *mutations]:
        fresh = data.copy()
        if name:
            fresh[name] = _replace(data[name], old, new)
        for header in (TRIAL, CROSS):
            (folder/header).write_text(fresh[header])
        run(["clang++", "-std=c++17", reverse, "-x", "c++", "-", "-o", binary],
            input=recorder(fresh), cwd=folder, text=True, check=True, timeout=15)
        result = run([binary], text=True, capture_output=True, timeout=5)
        assert result.returncode == int(bool(error)) and result.stderr.strip() == error, result.stderr
        if not error:
            check_rows(point, result.stdout.splitlines())
    print(point, "48 direct schedules, 4 invalid inputs, 8 setup blocks, 40 replays,",
          len(mutations), "mutations rejected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with TemporaryDirectory() as tmp:
        for point in ("four", "one"):
            check_point(point, Path(tmp))
