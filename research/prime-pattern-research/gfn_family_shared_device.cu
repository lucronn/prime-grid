// Physical test of the packed twelve-field verifier on two public radices.
#include "gfn_family_shared_launch.cuh"
#include "gfn_family_shared_compare.h"
#include "gfn_family_shared_oracle.cuh"
#include "gfn_family_shared_fixture.h"
#include <chrono>
#include <cstdio>
#include <cstring>
#include <dlfcn.h>

#if defined(__CUDA_ARCH__)
namespace shared_equality {
bool same(const unsigned*, const unsigned*, std::size_t);
}
#endif

namespace {
using U = unsigned;
using Image = std::vector<U>;
using Clock = std::chrono::steady_clock;
namespace wide = shared_wide;
namespace plan = ordinary_constants;
namespace scan = shared_rows;
namespace launch = shared_launch;
using shared_oracle::Reference;
constexpr int n = plan::length;
constexpr int words = 12*n;
constexpr auto bytes = launch::bytes;
static_assert(n == 2097152 && words*sizeof(U) == bytes);
static_assert(WIDE_PLAN == plan::multiplier && sizeof(fixture::head) == 62);

void check(cudaError_t status) { wide::checked(status); }
void require(bool valid, const char* message) {
    if (!valid) throw std::runtime_error(message);
}
#include "gfn_warp_sensor.cuh"

double milliseconds(Clock::time_point start) {
    return std::chrono::duration<double,std::milli>(Clock::now()-start).count();
}

template<class F>
void profile(const char* name, F fn, int lanes, int smem) {
    cudaFuncAttributes a{};
    check(cudaFuncGetAttributes(&a,fn));
    int active = 0;
    check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&active,fn,lanes,0));
    require(a.binaryVersion == 75 && a.maxThreadsPerBlock >= lanes && active > 0 &&
            a.sharedSizeBytes == size_t(smem),"kernel capacity");
    std::printf("RESOURCE %s %d %d %zu %zu %d\n",name,lanes,a.numRegs,
                a.sharedSizeBytes,a.localSizeBytes,active);
}

void device() {
    int ordinal = -1;
    cudaDeviceProp prop{};
    check(cudaGetDevice(&ordinal));
    check(cudaGetDeviceProperties(&prop,ordinal));
    require(std::strcmp(prop.name,"Tesla T4") == 0 && prop.major == 7 && prop.minor == 5 &&
            prop.multiProcessorCount == 40 && prop.cooperativeLaunch == 1,"unexpected device");
    std::printf("DEVICE %d %s %d.%d %d\n",plan::multiplier,prop.name,prop.major,prop.minor,
                prop.multiProcessorCount);
    profile("forward",wide::op::columns<false,false>,512,32768);
    profile("square",wide::op::middle<false>,256,16384);
    profile("product",wide::product_middle,256,16384);
    profile("inverse",wide::op::columns<false,true>,512,32768);
    profile("carry",wide::carry,256,26832);
}

Image download(const U* src) {
    Image data(words);
    check(cudaMemcpy(data.data(),src,bytes,cudaMemcpyDeviceToHost));
    return data;
}

bool congruent(const U* a, const U* b) {
    const auto left = download(a), right = download(b);
    return shared_equality::same(left.data(),right.data(),n);
}

struct Arena {
    std::array<launch::Slice,launch::count> buffers{};
    std::vector<uint2> table = dither_transform::roots();

    U* at(int index) const { return static_cast<U*>(buffers.at(index).address); }
    const uint2* roots() const { return static_cast<const uint2*>(buffers[launch::roots].address); }

    void verify_table() const {
        auto data = download(at(launch::roots));
        require(std::memcmp(data.data(),table.data(),bytes) == 0,"root image changed");
    }

    void prepare() {
        shared_oracle::check_roots(table);
        for (auto& buffer : buffers) {
            check(cudaMalloc(&buffer.address,bytes));
            buffer.size = bytes;
        }
        // Validate the actual extents before touching any device data.
        launch::detail::Engine valid(buffers.data(),buffers.size(),congruent);
        auto overlap = buffers;
        overlap[launch::right].address = at(launch::left)+1;
        bool rejected = false;
        try {
            launch::detail::Engine invalid(overlap.data(),overlap.size(),congruent);
        } catch (const std::invalid_argument&) { rejected = true; }
        require(rejected,"overlapping workspace accepted");
        check(cudaMemcpy(buffers[launch::roots].address,table.data(),bytes,cudaMemcpyHostToDevice));
        verify_table();
        std::printf("ARENA %zu %zu %zu OVERLAP REJECTED\n",buffers.size(),bytes,table.size());
    }

    void copy(int dst, int src) const {
        check(cudaMemcpy(at(dst),at(src),bytes,cudaMemcpyDeviceToDevice));
    }
    void put(int dst, const Image& host) const {
        require(host.size()==words,"truncated host image");
        check(cudaMemcpy(at(dst),host.data(),bytes,cudaMemcpyHostToDevice));
    }
    void packed(int dst, int a, int b, U factor) const {
        wide::calculate(at(dst),at(a),at(b),factor,at(launch::left),at(launch::right),roots());
    }
    void close() {
        for (auto& buffer : buffers) {
            check(cudaFree(buffer.address));
            buffer.address = nullptr;
        }
    }
};

// This failure is controlled. We synchronize before the injection so a
// device error cannot be mistaken for an interrupted host submission.
struct Interrupted {};
struct Counted : launch::detail::Engine {
    int squares = 0, products = 0, assignments = 0;
    bool inject;
    double arithmetic_ms = 0;
    Clock::time_point start;

    Counted(const Arena& a, bool fault)
        : Engine(a.buffers.data(),a.buffers.size(),congruent), inject(fault), start(Clock::now()) {}

    void multiply(int dst, int a, int b) {
        Engine::multiply(dst,a,b);
        ++products;
    }
    void square(int dst, bool triple) {
        Engine::square(dst,triple);
        ++squares;
        if (inject && squares == 113) {
            check(cudaDeviceSynchronize());
            throw Interrupted{};
        }
    }
    void three(int dst) { Engine::three(dst); ++assignments; }
    void copy(int dst, int src) { Engine::copy(dst,src); ++assignments; }
    bool same(int a, int b) {
        check(cudaDeviceSynchronize());
        arithmetic_ms = milliseconds(start);
        return Engine::same(a,b);
    }
};

std::array<scan::Word,4> terms() {
    scan::Bits bits;
    bits.fill(255);
    std::array<scan::Word,4> out;
    for (int i = 0; i < 4; ++i) {
        if (i == 3) {
            for (int bit = 0; bit < fixture::zeros; ++bit)
                bits[bits.size()-1-bit/8] &= ~(1u<<(bit%8));
        }
        const auto c = scan::corrections(bits);
        const int tail = i == 3;
        require(std::equal(c.local.limbs.begin(),c.local.limbs.end(),fixture::local[tail]) &&
                std::equal(c.weighted.limbs.begin(),c.weighted.limbs.end(),fixture::weighted[tail]),
                "incorrect correction");
        out[i] = c.weighted;
    }
    return out;
}

void group(const Arena& a, Reference& ref) {
    const auto corrections = terms();
    Image seed(words);
    for (int field = 0; field < 12; ++field) {
        const auto& digit = fixture::digits[field];
        for (int i = 0; i < n; ++i) seed[field*n+i] = digit[i%2];
        seed[field*n] = digit[2];
    }
    a.put(scan::seed,seed);
    for (int i = scan::end1; i <= scan::end3; ++i) a.copy(i,scan::seed);
    a.copy(scan::record1,scan::seed);
    U* record = a.at(scan::record1);
    for (int i = 1; i <= scan::interiors; ++i) {
        ref.calculate(record,record,record,i == scan::interiors ? 3 : 1);
        if (i == fixture::zeros) a.copy(scan::end4,scan::record1);
    }
    for (int i = scan::record2; i <= scan::record4; ++i) a.copy(i,scan::record1);
    const auto final_image = download(a.at(scan::end4));
    const auto weight = download(record);
    require(!shared_equality::same(seed.data(),final_image.data(),n),"degenerate endpoint");
    auto frozen = [&] {
        for (int i = scan::seed; i <= scan::record4; ++i) {
            const Image& expected = i < scan::end4 ? seed : i == scan::end4 ? final_image : weight;
            require(download(a.at(i)) == expected,"frozen record changed");
        }
        a.verify_table();
    };
    frozen();
    bool interrupted = false;
    try {
        Counted attempt(a,true);
        scan::compare(attempt,corrections);
    } catch (const Interrupted&) { interrupted = true; }
    require(interrupted,"expected interrupted scan");
    for (int j = scan::joint; j <= launch::right; ++j) check(cudaMemset(a.at(j),255,bytes));
    frozen();
    std::printf("RESTART 113 9 %d\n",fixture::zeros);
    Counted clean(a,false);
    require(scan::compare(clean,corrections),"full comparison failed");
    const double elapsed = milliseconds(clean.start);
    require(clean.squares == 3534 && clean.products == 78 && clean.assignments == 11,
            "incorrect full schedule");
    require(!congruent(a.at(scan::result),a.at(scan::seed)),"stale endpoint accepted");
    frozen();
    std::printf("GROUP %d %d %d %.6f %.6f STALE REJECTED\n",clean.squares,clean.products,
                clean.assignments,clean.arithmetic_ms,elapsed);
}

void public_power(const Arena& a, Reference& ref) {
    Image three(words);
    for (int j = 0; j < 12; ++j) three[j*n] = 3;
    a.put(0,three);
    a.copy(2,0);
    int triples = 0;
    for (int i = 1; i <= 60; ++i) {
        if (i == 60) a.copy(1,0);
        const U f = fixture::head[i] == '1' ? 3 : 1;
        triples += f == 3;
        ref.calculate(a.at(2),a.at(2),a.at(2),f);
        a.packed(0,0,0,f);
        if (i == 1 || i == 28 || i == 59 || i == 60)
            require(download(a.at(0)) == download(a.at(2)),"wrong public power");
    }
    require(download(a.at(0)) != download(a.at(1)),"equal operands");
    std::printf("PREFIX 60 %d 4 %d\n",triples,words);
}

void benchmarks(const Arena& a, Reference& ref) {
    constexpr int count = 32;
    constexpr char orders[][4] = {"STP","PTS","TSP","PST","TPS","SPT"};
    constexpr int live = scan::joint;
    const auto seed = download(a.at(0)), multiplier = download(a.at(1));
    // Before timing, compare every operation and both product aliases.
    for (int i = 0; i < 4; ++i) {
        const int b = i >= 2;
        const U f = i == 1 ? 3 : 1;
        a.copy(live,i == 3 ? 1 : 0);
        const int left = i == 3 ? 0 : live;
        const int right = i == 2 ? 1 : live;
        ref.calculate(a.at(2),a.at(0),a.at(b),f);
        a.packed(live,left,right,f);
        require(download(a.at(live)) == download(a.at(2)),"operation mismatch");
    }
    check(cudaMemset(a.at(live),255,sizeof(U)));
    require(download(a.at(live)) != download(a.at(2)),"missed changed word");
    for (int index = 0; index < 3; ++index) {
        U* dst = a.at(2+index);
        a.copy(2+index,0);
        for (int i = 0; i < count; ++i)
            ref.calculate(dst,dst,index == 2 ? a.at(1) : dst,index == 1 ? 3 : 1);
    }
    std::puts("VERIFIED STPP 3x32 DAMAGE REJECTED");
    GpuSensor sensor;
    cudaEvent_t begin, end;
    check(cudaEventCreate(&begin));
    check(cudaEventCreate(&end));
    for (int r = -1; r < 6; ++r) {
        for (int slot = 0; slot < 3; ++slot) {
            const char arm = orders[r < 0 ? 0 : r][slot];
            const int expected = arm == 'S' ? 2 : arm == 'T' ? 3 : 4;
            const int right = arm == 'P' ? 1 : live;
            const U factor = arm == 'T' ? 3 : 1;
            a.copy(live,0);
            check(cudaDeviceSynchronize());
            sensor.sample(r,slot);
            const auto start = Clock::now();
            check(cudaEventRecord(begin));
            for (int step = 0; step < count; ++step) a.packed(live,live,right,factor);
            check(cudaEventRecord(end));
            check(cudaEventSynchronize(end));
            const double host = milliseconds(start);
            float gpu = 0;
            check(cudaEventElapsedTime(&gpu,begin,end));
            require(gpu > 0 && host > 0,"invalid time");
            require(download(a.at(live)) == download(a.at(expected)),"timed endpoint mismatch");
            std::printf("BLOCK %d %d %c %d %.6f %.6f\n",r,slot,arm,count,gpu,host);
        }
    }
    check(cudaEventDestroy(begin));
    check(cudaEventDestroy(end));
    require(download(a.at(0)) == seed && download(a.at(1)) == multiplier,"operand mutation");
    a.verify_table();
    std::puts("PROTECTED 2 ROOTS 21 ENDPOINTS");
}
} // namespace

int main() {
    try {
        device();
        Arena arena;
        arena.prepare();
        Reference ref;
        public_power(arena,ref);
        group(arena,ref);
        public_power(arena,ref);
        benchmarks(arena,ref);
        ref.close();
        arena.close();
        check(cudaDeviceSynchronize());
        std::printf("PASS PUBLIC %d\n",plan::multiplier);
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr,"FAILED %d %s\n",plan::multiplier,e.what());
        return 1;
    }
}
