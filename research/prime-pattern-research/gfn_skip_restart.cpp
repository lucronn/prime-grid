// Execute the worker's snapshot and restart logic with small tagged arithmetic images.
#include <array>
#include <cassert>
#include <cstring>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>
#include <gfn_export_schedule.h>

using U = uint32_t;
constexpr int size = 256;
namespace pair_transform { constexpr int words = 11*size; }
constexpr size_t bytes = pair_transform::words*sizeof(U);
constexpr int cudaMemcpyDeviceToDevice = 1;
constexpr int cudaMemcpyDeviceToHost = 2;
constexpr int cudaMemcpyHostToDevice = 3;
struct { U x; } blockIdx{0}, blockDim{256}, threadIdx{0};
std::string fault;
int cycle = -1, phase_id = -1;
int restores = 0, parity_restores = 0, audits = 0, visits = 0, scored = 0;
U* working_input = nullptr;
U* working_temp = nullptr;
U* shared_scratch = nullptr;
U* saved_images = nullptr;

void require(bool ok, const char* msg) { if (!ok) throw std::runtime_error(msg); }
void check(int status) { assert(status==0); }
void atomicOr(U* ptr, U bits) { *ptr |= bits; }
int cudaGetLastError() { return 0; }
int cudaMemset(void* dst, int pattern, size_t len) {
    std::memset(dst,pattern,len);
    return 0;
}
int cudaMemcpy(void* dst, const void* src, size_t len, int mode) {
    std::memcpy(dst,src,len);
    if (cycle<0 || mode!=cudaMemcpyDeviceToDevice) return 0;
    if (len==bytes) {
        assert(dst==working_input);
        ++restores;
        if (fault=="word_restore" && cycle==3) static_cast<U*>(dst)[pair_transform::words-1] ^= 1;
    } else {
        assert(len==size);
        ++parity_restores;
        if (fault=="parity_restore" && cycle==4) static_cast<uint8_t*>(dst)[size-1] ^= 1;
    }
    return 0;
}
template<class T> T* allocate(size_t count) {
    assert(!saved_images);
    return saved_images = new T[count]{};
}
int cudaFree(U* ptr) {
    assert(ptr==saved_images);
    delete[] ptr;
    saved_images = nullptr;
    return 0;
}
template<class F> double elapsed(F work, int count) {
    work();
    return count;
}
#include "block.h"

U update(U x, U m) { return x*31+m; }
struct Reference {
    U value;
    void step(U m) { value = update(value,m); }
    void read(const Reference& other) { value = other.value; }
};
struct Boundary {
    U error = 0;
    U* alarm = &error;
    Reference reference{};
};

struct Signed {
    U* input;
    U* work;
    void step(U m) { input[0] = update(input[0],m); }
    void audit(Boundary& b) const {
        require(input[0]==b.reference.value,"control value");
        ++audits;
    }
};

struct Vector {
    U* input;
    U* work;
    uint8_t* parity;
    uint8_t* next;
    void step(U m) {
        assert(parity!=next && *parity==((~input[0])&1));
        input[0] = ~update(~input[0],m);
        std::memset(next,0,size);
        *next = uint8_t((~input[0])&1);
        std::swap(parity,next);
    }
    void audit(Boundary& b) const {
        require(~input[0]==b.reference.value && *parity==(b.reference.value&1),"revised value");
        ++audits;
    }
};

template<class Engine>
double simulate(Engine& engine, U* scratch, const U* plan, int count) {
    if (cycle>=0) {
        assert(engine.input==working_input && engine.work==working_temp && shared_scratch==scratch);
        assert(count==(phase_id ? 1537 : 1584));
        ++visits;
        if (cycle>=4) scored += count;
    }
    for (int i=0; i<count; ++i) engine.step(plan[i]);
    return count;
}
double ring_slice(Signed& engine, U* scratch, const U* plan, int count) {
    const double elapsed_ms = simulate(engine,scratch,plan,count);
    if (cycle==7 && fault=="control_exit") engine.input[1] ^= 1;
    return elapsed_ms;
}
double skip_slice(Vector& engine, U* scratch, const U* plan, int count) {
    if (cycle==0) assert(engine.next[size-1]==255);
    const double elapsed_ms = simulate(engine,scratch,plan,count);
    if (cycle==0 && fault=="reference") engine.input[0] ^= 1;
    if (cycle==9 && fault=="word_exit") engine.input[1] ^= 1;
    if (cycle==8 && fault=="parity_exit") engine.parity[size-1] ^= 1;
    if (cycle==10 && phase_id==1 && fault=="wrong_bank") std::swap(engine.parity,engine.next);
    return elapsed_ms;
}

struct Phase {
    using Image = std::array<U,pair_transform::words>;
    Image first{}, second{}, third{}, temp{};
    uint8_t a[size]{}, b[size]{};
    U token = 0;
    U* scratch = &token;
    Signed octet{first.data(),temp.data()}, paired{second.data(),temp.data()};
    Vector vector{third.data(),temp.data(),a,b};
    Reference six;

    explicit Phase(U seed): six{seed} {
        first[0] = second[0] = seed;
        third[0] = ~seed;
        a[0] = seed&1;
    }
    void audit(Boundary&, int, int) {
        assert(six.value==first[0] && six.value==second[0] && six.value==~third[0]);
        assert(*vector.parity==(six.value&1));
    }
    #include <gfn_warp_trial.cuh>
};

Phase* phases[2];
struct GpuSensor {
    void sample(int round, int phase) {
        cycle = round;
        phase_id = phase;
        working_input = phases[phase]->octet.input;
        working_temp = phases[phase]->octet.work;
        shared_scratch = phases[phase]->scratch;
        std::printf("SENSOR %d %d\n",cycle,phase);
    }
};
#include "snapshots.h"

int main(int argc, char** argv) try {
    if (argc==2) fault = argv[1];
    Boundary boundary;
    Phase mixed(3), plain(3);
    image_controls(live_image(mixed),live_image(plain),boundary.alarm);
    phases[0] = &mixed;
    phases[1] = &plain;
    soak(mixed,plain,boundary);
    assert(visits==48 && restores==48 && parity_restores==24 && audits==4 && scored==49936);
    return 0;
} catch (const std::exception& error) {
    delete[] saved_images;
    std::fprintf(stderr,"%s\n",error.what());
    return 1;
}
