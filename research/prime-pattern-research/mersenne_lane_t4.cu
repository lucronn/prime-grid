// Isolated 10M auxiliary-plane and matched carry benchmark. No candidate search.
#include <cuda_runtime.h>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <dlfcn.h>
#include <stdexcept>
#include <string>
#include <vector>
#include "mersenne_lane_field.cuh"
#include "mersenne_lane_binary.cuh"
#include "mersenne_lane_carry.cuh"
#include "mersenne_lane_rows.cuh"

namespace stage {

template<bool Packed>
__global__ void oddRows(Plane<Packed> plane, const Pair* powers) {
    combineRows<false>(plane, Plane<Packed>{}, powers, blockIdx.x*blockDim.x+threadIdx.x);
}

using U64 = unsigned long long;
using I64 = long long;
using Wide = __int128_t;

void check(cudaError_t rc) {
    if (rc != cudaSuccess) throw std::runtime_error(cudaGetErrorString(rc));
}

template<class T>
T* device(size_t count) {
    T* ptr = nullptr;
    check(cudaMalloc(reinterpret_cast<void**>(&ptr),count*sizeof(T)));
    return ptr;
}

template<class T>
void upload(T* dst, const std::vector<T>& src) {
    check(cudaMemcpy(dst,src.data(),src.size()*sizeof(T),cudaMemcpyHostToDevice));
}

template<class T>
void save(const char* name, const T* ptr, size_t count) {
    std::vector<T> host(count);
    check(cudaMemcpy(host.data(),ptr,count*sizeof(T),cudaMemcpyDeviceToHost));
    auto* f = std::fopen(name,"wb");
    if (!f || std::fwrite(host.data(),sizeof(T),count,f) != count || std::fclose(f))
        throw std::runtime_error("failed to record verification data");
}

struct Inputs {
    unsigned* n31 = device<unsigned>(N);
    U64* n61 = device<U64>(N);
    Pair* powers = device<Pair>(L);
    I64* digits = device<I64>(N);
    I64* outgoing = device<I64>(N/2);
    std::vector<Pair> seed = std::vector<Pair>(M);

    Inputs() {
        std::vector<Pair> twiddle(L);
        twiddle[0] = {1,0};
        const Pair root{227330,479828};
        for (unsigned k = 1; k < L; ++k) twiddle[k] = mul(twiddle[k-1],root);
        if (twiddle[L/2].a != P-1 || twiddle[L/2].b != 0 || mul(root,conj(root)).a != 1)
            throw std::runtime_error("incorrect root");
        upload(powers,twiddle);

        // Negative endpoints with slack, perturbed by one at digit zero.
        // Produce only the two primary residues and weighted input, never the quotient.
        constexpr I64 r = EXP%N, h = 1ll << (EXP/N-1), small = h+(1ll<<25)-1;
        std::vector<unsigned> a(N);
        std::vector<U64> b(N);
        for (unsigned j = 0; j < M; ++j) {
            const unsigned pos = j%5*L+j%L;
            I64 folded[2]{};
            for (unsigned t = 0; t < 8; ++t) {
                for (unsigned s = 0; s < 2; ++s) {
                    const unsigned k = 2*(j+M*t)+s;
                    const unsigned index = 2*(pos+M*t)+s;
                    const I64 f = (N-1ull*k*EXP%N)%N;
                    const I64 old = -small-h*(f < r);
                    const I64 count = 2*N-1-f;
                    const I64 big = r+std::max<I64>(0,r-1-f);
                    const I64 both = std::max<I64>(0,r-std::abs(f-r+1))
                                   + 2*std::max<I64>(0,r-std::abs(f+N-r+1));
                    const Wide raw = Wide(small)*small*count + 2*Wide(h)*small*big
                                   + Wide(h)*h*both + 2*old + (k == 0);
                    a[index] = unsigned(raw % ((1u<<31)-1));
                    b[index] = U64(raw % ((1ull<<61)-1));
                    folded[s] += (old+(k == 0))*(1ll << ((10*f)%19));
                }
            }
            seed[pos] = {unsigned((folded[0]%P+P)%P),unsigned((folded[1]%P+P)%P)};
        }
        upload(n31,a);
        upload(n61,b);
    }
};

template<bool Packed>
__global__ void expand(Plane<Packed> data, Pair* output) {
    const unsigned i = blockIdx.x*blockDim.x+threadIdx.x;
    output[i] = data.read(i);
}

template<bool Packed>
struct Trial {
    Inputs& input;
    Plane<Packed> seed, scratch, inverse, next;

    static Plane<Packed> allocate() {
        return {device<unsigned>(Packed ? M : 2*M), Packed ? device<unsigned char>(M) : nullptr};
    }

    explicit Trial(Inputs& data) : input(data), seed(allocate()), scratch(allocate()),
                                  inverse(allocate()), next(allocate()) {
        if constexpr (Packed) {
            std::vector<unsigned> low(M);
            std::vector<unsigned char> high(M);
            Plane<true> host{low.data(),high.data()};
            for (unsigned i = 0; i < M; ++i) host.write(i,input.seed[i]);
            upload(seed.low,low);
            upload(seed.high,high);
        } else {
            upload(reinterpret_cast<Pair*>(seed.low),input.seed);
        }
    }

    void forward() { binary<false,Packed>(seed,scratch,inverse,input.powers); }
    void rowSquare() { oddRows<<<L/256+1,128>>>(inverse,input.powers); }
    void backward() { binary<true,Packed>(inverse,scratch,inverse,input.powers); }
    void transform() { forward(); rowSquare(); backward(); }

    template<bool Correct>
    void carry() {
        laneCarry<Correct,Packed><<<M/128,128>>>(input.n31,input.n61,inverse,next,input.digits,input.outgoing);
    }

    void full() { transform(); carry<true>(); }

    void record() {
        full();
        check(cudaGetLastError());
        check(cudaDeviceSynchronize());
        const std::string prefix = Packed ? "packed-" : "wide-";
        Pair* temp = device<Pair>(M);
        auto recordPlane = [&](const char* name, Plane<Packed> plane) {
            expand<<<M/128,128>>>(plane,temp);
            check(cudaGetLastError());
            save((prefix+name).c_str(),temp,M);
        };
        recordPlane("input",seed);
        recordPlane("inverse",inverse);
        recordPlane("next",next);
        save((prefix+"digits").c_str(),input.digits,N);
        save((prefix+"outgoing").c_str(),input.outgoing,N/2);
        check(cudaFree(temp));
    }
};

struct Clocks {
    using Device = struct nvmlDevice_st*;
    Device gpu{};
    using Read = int (*)(Device,int,unsigned*);
    Read get{};

    Clocks() {
        auto library = dlopen("libnvidia-ml.so.1",RTLD_NOW);
        if (!library) throw std::runtime_error("missing NVML");
        auto init = reinterpret_cast<int (*)()>(dlsym(library,"nvmlInit_v2"));
        auto handle = reinterpret_cast<int (*)(unsigned,Device*)>(
            dlsym(library,"nvmlDeviceGetHandleByIndex_v2"));
        get = reinterpret_cast<Read>(dlsym(library,"nvmlDeviceGetClockInfo"));
        if (!init || !handle || !get || init() || handle(0,&gpu))
            throw std::runtime_error("NVML initialization failed");
    }
    unsigned mhz(int domain) {
        unsigned v = 0;
        if (get(gpu,domain,&v) || !v) throw std::runtime_error("clock read failed");
        return v;
    }
};

template<class Kernel>
void resources(const char* name, Kernel kernel) {
    cudaFuncAttributes attr{};
    check(cudaFuncGetAttributes(&attr,kernel));
    std::printf("RESOURCE %s %d %zu %zu %d\n",name,attr.numRegs,attr.localSizeBytes,
                attr.sharedSizeBytes,attr.maxThreadsPerBlock);
}

void run() {
    cudaDeviceProp info{};
    check(cudaGetDeviceProperties(&info,0));
    std::printf("DEVICE %s %d %d %u %u\n",info.name,info.major,info.minor,EXP,N);
    resources("base",laneCarry<false,true>);
    resources("correct5",laneCarry<true,true>);
    resources("correct8",laneCarry<true,false>);
    resources("odd5",oddRows<true>);
    resources("odd8",oddRows<false>);
    resources("first5",lane_binary::pass<false,true,true>);
    resources("second5",lane_binary::pass<false,true,false>);
    resources("first8",lane_binary::pass<false,false,true>);
    resources("second8",lane_binary::pass<false,false,false>);
    Inputs data;
    Trial<true> packed(data);
    Trial<false> wide(data);
    packed.full();
    wide.full();
    check(cudaGetLastError());
    check(cudaDeviceSynchronize());
    Clocks clocks;
    cudaEvent_t begin, end;
    check(cudaEventCreate(&begin));
    check(cudaEventCreate(&end));
    auto step = [&](unsigned arm) {
        switch (arm) {
            case 0: packed.carry<false>(); break;
            case 1: packed.full(); break;
            case 2: wide.full(); break;
            case 3: packed.transform(); break;
            case 4: wide.transform(); break;
            case 5: packed.carry<true>(); break;
            default: throw std::logic_error("arm");
        }
    };

    for (unsigned i = 0; i < 384; ++i) step(i%6);
    check(cudaGetLastError());
    check(cudaDeviceSynchronize());
    constexpr unsigned sequence[] = {0,1,5,2,4,3};
    constexpr unsigned order[][6] = {{0,1,2,3,4,5},{2,0,4,5,3,1}};
    constexpr unsigned repeats = 48;
    for (unsigned round = 0; round < 24; ++round) {
        const unsigned index = round%12;
        const unsigned shift = index < 6 ? index : 11-index;
        for (unsigned offset : sequence) {
            const unsigned arm = order[round/12][(offset+shift)%6];
            unsigned before = clocks.mhz(1);
            check(cudaEventRecord(begin));
            for (unsigned i = 0; i < repeats; ++i) step(arm);
            check(cudaEventRecord(end));
            check(cudaGetLastError());
            check(cudaEventSynchronize(end));
            float ms = 0;
            check(cudaEventElapsedTime(&ms,begin,end));
            std::printf("TIME %u %u %u %.8f %u %u %u\n",
                        round,arm,repeats,ms,before,clocks.mhz(1),clocks.mhz(2));
        }
        std::fflush(stdout);
    }
    check(cudaEventDestroy(begin));
    check(cudaEventDestroy(end));
    packed.carry<false>();
    check(cudaGetLastError());
    save("base_digits",data.digits,N);
    save("base_outgoing",data.outgoing,N/2);
    packed.record();
    wide.record();
    std::puts("DONE");
}
}  // namespace stage

int main() {
    try {
        stage::run();
        return 0;
    } catch (const std::exception& error) {
        std::fprintf(stderr,"GPU replay failed: %s\n",error.what());
        return 1;
    }
}
