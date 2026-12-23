// Compare the same signed K row calculation on eight independent images.
#include "gfn_pair_transform.cuh"
#include "gfn_family_fixtures.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <map>
#include <stdexcept>
#include <vector>

namespace {
using namespace pair_transform;
namespace kernels = pair_transform::detail;
using Clock = std::chrono::steady_clock;
constexpr int jobs = 8, planes = jobs*fields;
constexpr int stride = words + 129*32; // move each next image by 129 cache lines
constexpr int total = jobs*stride;
constexpr size_t bytes = sizeof(U)*total;
constexpr int repeats = 4;
constexpr char orders[4][5] = {"KGID", "GDKI", "DIGK", "IKDG"};
static_assert(fields == 11 && words == 23068672 && sizeof(Bank) == 2831232);

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

void check(cudaError_t rc) {
    if (rc != cudaSuccess) throw std::runtime_error(cudaGetErrorString(rc));
}

template<class T> T* allocate(size_t count) {
    T* device = nullptr;
    check(cudaMalloc(&device, count*sizeof(T)));
    return device;
}

template<class Kernel> void resources(char label, Kernel kernel) {
    cudaFuncAttributes attr{};
    int active = 0;
    check(cudaFuncGetAttributes(&attr,kernel));
    check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&active,kernel,256,0));
    std::printf("RESOURCE %c %d %zu %zu %d\n", label, attr.numRegs,
                attr.sharedSizeBytes, attr.localSizeBytes, active);
    require(attr.binaryVersion == 75 && attr.numRegs > 0 && attr.localSizeBytes == 0 &&
            attr.sharedSizeBytes == 17408 && active >= 3, "unsuitable middle kernel");
}

// Use a separate small integer for each job and digit. Each field
// starts with the same coefficient in that job before forward columns.
__global__ void generate(U* input, U seed) {
    const U index = blockIdx.x*blockDim.x+threadIdx.x;
    if (index >= jobs*size) return;
    U x = index + seed;
    x ^= x >> 16;
    x *= 0x7feb352du;
    x ^= x >> 15;
    x *= 0x846ca68bu;
    x ^= x >> 16;
    const U value = (x & 0xfffffffu) - 0x8000000u;
    for (int f = 0; f < fields; ++f)
        input[(index/size)*stride+f*size+index%size] = value;
}

__global__ void compare(const U* a, const U* b, U* mismatch, int rotate) {
    const int i = blockIdx.x*blockDim.x + threadIdx.x;
    if (i < total && a[i] != b[(i+rotate)%total]) atomicOr(mismatch,1u);
}

struct Schedule {
    std::array<kernels::Route,planes> row{};
    const U* moduli;

    bool valid() const {
        std::array<bool,planes> used{};
        for (const auto& item : row) {
            if (item.bank >= planes || item.offset >= total) return false;
            const int job = item.offset/stride;
            const int start = item.offset%stride;
            if (start%16384 || start/16384 >= fields) return false;
            const int slot = job*fields + start/16384;
            if (used[slot] || moduli[item.bank] != moduli[slot]) return false;
            used[slot] = true;
        }
        return true;
    }

    Schedule(const U* q, char mode):moduli(q) {
        std::map<U,U> first;
        for (U i = 0; i < planes; ++i) {
            const U bank = first.emplace(q[i],i).first->second;
            row[i] = {(i/fields)*stride+(i%fields)*16384, mode=='D' ? i : bank};
        }
        if (mode != 'G')
            std::stable_sort(row.begin(), row.end(), [q](auto a, auto b) {
                return q[a.bank] < q[b.bank];
            });
        require(valid(),"invalid field schedule");
    }

    void install() const {
        require(valid(),"invalid upload");
        check(cudaMemcpyToSymbol(kernels::schedule,row.data(),sizeof(row)));
    }
};

struct Pass {
    U* input = allocate<U>(total);
    U* work = allocate<U>(total);
    U* reference = allocate<U>(total);
    U* mismatch = allocate<U>(1);
    Bank* banks = allocate<Bank>(planes);
    cudaEvent_t start{}, stop{};

    Pass() {
        check(cudaEventCreate(&start));
        check(cudaEventCreate(&stop));
    }

    ~Pass() {
        cudaEventDestroy(start);
        cudaEventDestroy(stop);
        cudaFree(input);
        cudaFree(work);
        cudaFree(reference);
        cudaFree(mismatch);
        cudaFree(banks);
    }

    void control(U* data, bool same) const {
        for (int j = 0; j < jobs; ++j)
            kernels::middle<<<dim3(512,fields),256>>>(data+j*stride, banks+(same ? 0 : j*fields));
        check(cudaGetLastError());
    }

    bool matches(int rotate) const {
        check(cudaMemset(mismatch,0,sizeof(U)));
        compare<<<(total+255)/256,256>>>(work,reference,mismatch,rotate);
        check(cudaGetLastError());
        U flag = 0;
        check(cudaMemcpy(&flag,mismatch,sizeof(flag),cudaMemcpyDeviceToHost));
        return flag == 0;
    }

    void prepare(int common) {
        const auto began = Clock::now();
        const U* q = common == 11 ? same_fields : mixed_fields;
        std::map<U,int> first;
        std::vector<Bank> host(1);
        for (int i = 0; i < planes; ++i) {
            auto placement = first.emplace(q[i],i);
            if (placement.second) {
                kernels::make_roots(host.data(),q[i]);
                check(cudaMemcpy(banks+i,host.data(),sizeof(Bank),cudaMemcpyHostToDevice));
            } else {
                check(cudaMemcpy(banks+i,banks+placement.first->second,sizeof(Bank),
                                 cudaMemcpyDeviceToDevice));
            }
        }
        require(first.size() == size_t(common+(fields-common)*jobs),"wrong field union");
        Schedule broken(q,'G');
        std::swap(broken.row[0].bank,broken.row[1].bank);
        require(!broken.valid(),"swapped roots accepted");
        broken.row[1] = broken.row[0] = {0,0};
        require(!broken.valid(),"duplicate owner accepted");
        check(cudaMemset(input,0xa5,bytes));
        generate<<<jobs*size/256,256>>>(work,0x15300u+common);
        check(cudaGetLastError());
        for (int j = 0; j < jobs; ++j)
            kernels::columns<false><<<dim3(256,fields),512>>>(input+j*stride,work+j*stride,banks+j*fields);
        check(cudaGetLastError());
        check(cudaMemcpy(reference,input,bytes,cudaMemcpyDeviceToDevice));
        control(reference,common==11);
        check(cudaMemcpy(work,reference,bytes,cudaMemcpyDeviceToDevice));
        require(matches(0) && !matches(stride),"comparison controls failed");
        const double ms = std::chrono::duration<double,std::milli>(Clock::now()-began).count();
        std::printf("FIXTURE %d %zu %d %.6f\n",common,first.size(),total,ms);
    }

    void measure(int common, int round, char arm) const {
        const int span = arm == 'G' ? 512 : 8;
        if (arm != 'K') Schedule(common == 11 ? same_fields : mixed_fields,arm).install();
        double gpu = 0, host = 0;
        for (int t = 0; t < repeats; ++t) {
            check(cudaMemcpy(work,input,bytes,cudaMemcpyDeviceToDevice));
            check(cudaDeviceSynchronize());
            const auto before = Clock::now();
            check(cudaEventRecord(start));
            if (arm == 'K') {
                control(work,common==11);
            } else {
                kernels::batch<<<dim3(span,planes,512/span),256>>>(work,banks);
                check(cudaGetLastError());
            }
            check(cudaEventRecord(stop));
            check(cudaEventSynchronize(stop));
            host += std::chrono::duration<double,std::milli>(Clock::now()-before).count();
            float ms = 0;
            check(cudaEventElapsedTime(&ms,start,stop));
            require(ms > 0 && matches(0),"timing or signed result mismatch");
            gpu += ms;
        }
        std::printf("TIME %d %d %c %.9f %.9f\n", common,round,arm,gpu,host);
    }

    void run(int common) {
        prepare(common);
        for (int round = -4; round < 16; ++round) {
            const char* order = orders[(round+4)%4];
            for (int slot = 0; slot < 4; ++slot) measure(common,round,order[slot]);
        }
    }
};
} // namespace

int main() {
    try {
        cudaDeviceProp device{};
        check(cudaGetDeviceProperties(&device,0));
        require(device.major == 7 && device.minor == 5 && device.multiProcessorCount == 40 &&
                std::strstr(device.name,"T4"),"expected Tesla T4");
        resources('K',kernels::middle);
        resources('I',kernels::batch);
        Pass pass;
        pass.run(9);
        pass.run(11);
        check(cudaDeviceSynchronize());
        std::puts("PASS FAMILY BATCH");
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr,"%s\n",e.what());
        return 1;
    }
}
