// Execute the packaged host control flow on tagged, one-word images.
// Bits 0..29 encode the multiplier sequence. Bits 30..31 distinguish legal
// representations after one continuous exit and 24 sliced exits.
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>
#include "gfn_export_schedule.h"

using U = unsigned;
constexpr int bytes = sizeof(U), cudaMemcpyDeviceToDevice = 0;
constexpr U mask = (1u<<30)-1;
struct dim3 { dim3(int,int) {} };
void require(bool ok,const char* msg) { if (!ok) throw std::runtime_error(msg); }
void check(int status) { require(!status,"launch failure"); }
template<class F> double elapsed(F body,int n) { body(); return n; }
template<class T> T* allocate(size_t n) { return new T[n]{}; }
int cudaFree(U* ptr) { delete[] ptr; return 0; }
int cudaGetLastError() { return 0; }

std::string fault;
int round_id = -1, phase_id = -1;
int audits = 0, visits = 0, restores = 0, measured_steps = 0;
U banks[2], scratch[2], draws[2], inputs[2], buffers[2];
U* timed_input = nullptr;
U* timed_work = nullptr;
bool weighted = false;
int next_bit = 0;
constexpr char bits[] = ECHO_MIXED_BITS;

int cudaMemcpy(U* dst,const U* src,int n,int mode) {
    require(n==bytes && mode==cudaMemcpyDeviceToDevice,"copy size");
    *dst = *src;
    if (round_id>=0 && dst==timed_input) {
        ++restores;
        if (fault=="restore" && round_id==3) *dst ^= 1;
    }
    return 0;
}

U update(U word,U multiplier) {
    return (word&~mask) | (((word&mask)*31+multiplier)&mask);
}
struct Direct {
    U word;
    U* input = &word;
    void step(U multiplier) { word = update(word,multiplier); }
};
struct Reference {
    U expected = 0;
    void read(Direct six) { expected = six.word; }
};
struct Boundary { U* alarm = nullptr; Reference reference; };
struct Signed {
    U* roots;
    U* draws;
    U* input;
    U* work;
    void audit(Boundary& b) {
        require((*input&mask)==b.reference.expected,"wrong continuous value");
        if (roots==banks+1) require((*input>>30)==3,"missing continuous representation");
        ++audits;
    }
};

namespace pair_transform {
constexpr int fields = 11;
constexpr size_t words = 1;
template<bool Weighted> struct Kernels {
    template<bool Inverse> static void columns(U* work,U* src,U* roots) {
        require(roots==banks+Weighted,"wrong column bank");
        if (Inverse) {
            require(src==work && weighted==Weighted,"inverse arguments");
            return;
        }
        weighted = Weighted;
        *work = *src;
        if (round_id>=0) {
            require(work==timed_work && src==timed_input,"different buffers");
            require(*src==U(3+phase_id),"wrong starting image");
            next_bit = 0;
            ++visits;
        }
    }
    static void middle(U*,U* roots) {
        require(roots==banks+Weighted && weighted==Weighted,"wrong middle bank");
    }
};
using Original = Kernels<false>;
using Revised = Kernels<true>;
namespace oct_detail {
template<bool I> void columns(U* x,U* y,U* z) { Original::columns<I>(x,y,z); }
void middle(U* x,U* y) { Original::middle(x,y); }
}
namespace floor_detail {
template<bool I> void columns(U* x,U* y,U* z) { Revised::columns<I>(x,y,z); }
void middle(U* x,U* y) { Revised::middle(x,y); }
}
}

void record(U* work,U m) {
    if (round_id>=0) {
        require(next_bit<(phase_id ? 1537 : 1584),"extra step");
        const U expected = phase_id || bits[next_bit]=='0' ? 1 : 3;
        require(m==expected,"wrong multiplier");
        ++next_bit;
        if (round_id>=4) ++measured_steps;
    }
    *work = update(*work,m);
}
namespace ring {
constexpr int blocks=76, threads=512;
template<int A> void pipeline() {}
}
namespace floor_ring {
#if TEST_SPLIT
constexpr int blocks=40, block_threads=1024, shared_bytes=65536;
#else
constexpr int blocks=76, threads=512;
#endif
template<int A> void pipeline() {}
}
int cudaLaunchCooperativeKernel(const void* kernel,int blocks,int threads,void** args,int shared,void*) {
    if (weighted && TEST_SPLIT)
        require(blocks==40 && threads==1024 && shared==65536,"split grid shape");
    else
        require(blocks==76 && threads==512 && shared==0,"grid shape");
    const auto arg = [&](int k) {return *static_cast<U**>(args[k]);};
    require(arg(2)==banks+weighted,"wrong ring bank");
    if (round_id>=0) {
        require(arg(0)==timed_work && arg(1)==scratch+phase_id && arg(3)==draws+phase_id,
                "wrong timed arguments");
    }
    auto one = weighted ? floor_ring::pipeline<1> : ring::pipeline<1>;
    auto three = weighted ? floor_ring::pipeline<3> : ring::pipeline<3>;
    if (kernel==reinterpret_cast<const void*>(one)) record(arg(0),1);
    else if (kernel==reinterpret_cast<const void*>(three)) record(arg(0),3);
    else return 1;
    return 0;
}
void exit_step(bool revised,U* work,U* table,U* input,U multiplier) {
    require(weighted==revised,"wrong strict exit");
    record(work,multiplier);
    *input = *work;
    if (weighted) *input = (*input ^ (1u<<30)) | (1u<<31);
    if (round_id<0) return;
    require(table==draws+phase_id && input==timed_input,"wrong exit pointers");
    require(next_bit==(phase_id ? 1537 : 1584),"incomplete interval");
    if (fault=="reference" && round_id==0 && weighted) *input ^= 1;
    if (fault=="repeat" && round_id==9 && weighted) *input ^= 1u<<30;
}
namespace oct_carry {
template<bool> void launch(U* w,U*,U* t,U* x,U*,U m) { exit_step(false,w,t,x,m); }
}
namespace floor_carry {
template<bool> void launch(U* w,U*,U* t,U* x,U*,U m) { exit_step(true,w,t,x,m); }
}
#include "compiled_slices.h"

struct Phase {
    U vector_in, vector_work;
    Direct six, paired;
    Signed octet, vector;
    U* scratch;
    explicit Phase(int p) : vector_in(3+p), six{vector_in}, paired{vector_in},
        octet{banks,draws+p,inputs+p,buffers+p}, vector{banks+1,draws+p,&vector_in,&vector_work},
        scratch(::scratch+p) {
        *octet.input = vector_in;
        if (fault=="bank") vector.roots = banks;
    }
    void audit(Boundary&,int,int block) {
        require(paired.word==six.word && *octet.input==six.word && (vector_in&mask)==six.word,
                "sliced reference");
        if (block==3) require(vector_in>>30==2,"missing segmented representation");
    }
    #include "gfn_warp_trial.cuh"
};

constexpr int size = sizeof(U);
struct GpuSensor {
    void sample(int round,int phase) {
        round_id = round;
        phase_id = phase;
        timed_input = inputs+phase;
        timed_work = buffers+phase;
        std::printf("SENSOR %d %d\n",round,phase);
    }
};
#include "compiled_soak.h"

int main(int argc,char** argv) try {
    if (argc==2) fault=argv[1];
    Boundary boundary;
    Phase mixed(0), plain(1);
    soak(mixed,plain,boundary);
    require(audits==4 && visits==48 && restores==48 && measured_steps==49936,"coverage");
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr,"%s\n",error.what());
    return 1;
}
