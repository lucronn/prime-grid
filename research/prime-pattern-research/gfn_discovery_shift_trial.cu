// Matched full-width chains. The only timed difference is the internal boundary.
#include "gfn_discovery_shift_segment.cuh"
#include <cstdio>
#include <cstring>
#include <dlfcn.h>
#include <random>
#include <vector>

namespace {
using U = unsigned;
using I = int64_t;
using Wide = __int128;
using shift_segment::Buffers;
using pair_transform::Bank;
constexpr int length = pair_transform::size;
constexpr int fields = pair_transform::fields;
constexpr int words = length*fields;
constexpr size_t bytes = sizeof(U)*words;
static_assert(words==23068672 && words%256==0);

void check(cudaError_t result) { shift_segment::checked(result); }
void require(bool condition, const char* reason) {
    if (!condition) throw std::runtime_error(reason);
}

#include "shift_schedule.h"
#include "gfn_warp_sensor.cuh"

template<class T>
T* allocate(size_t count) {
    T* pointer = nullptr;
    check(cudaMalloc(reinterpret_cast<void**>(&pointer),sizeof(T)*count));
    return pointer;
}

__global__ void compare(const U* c, const U* r, const U* d, U* alarm) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    const U flag = U(c[i]!=r[i]) | (U(c[i]!=d[i])<<1);
    if (flag) atomicOr(alarm,flag);
}

void oracle(Buffers engine) {
    std::vector<U> host(words);
    for (int j=0; j<fields; ++j) {
        require(prime[j]==oriented::primes[j],"wrong physical prime order");
        for (int i=0; i<length; ++i) {
            const I r = initial[j][i!=0];
            host[j*length+i] = U((i+j)%2 ? r-prime[j] : r);
        }
    }
    check(cudaMemcpy(engine.input,host.data(),bytes,cudaMemcpyHostToDevice));
    const U multipliers[] = {1,3};
    shift_segment::advance(engine,multipliers,2,true);
    check(cudaMemcpy(host.data(),engine.input,bytes,cudaMemcpyDeviceToHost));
    for (int i=0; i<length; ++i) {
        const Wide value = 1536*second_coefficient(i);
        for (int j=0; j<fields; ++j) {
            const I q = prime[j], x = int32_t(host[j*length+i]);
            require(16*std::abs(x)<(j<5 ? 17 : 16)*q,"word interval");
            require((I(value%q)*scale[j]-x)%q==0,"cubic mismatch");
        }
    }
    std::printf("ORACLE %d\n",words);
}

void trial() {
    int ordinal = 0;
    cudaDeviceProp device{};
    check(cudaGetDevice(&ordinal));
    check(cudaGetDeviceProperties(&device,ordinal));
    std::printf("DEVICE %s %d.%d %d %d\n",device.name,device.major,device.minor,
                device.multiProcessorCount,int(device.cooperativeLaunch));
    require(!std::strcmp(device.name,"Tesla T4"),"expected T4");
    shift_segment::resources();
    auto* roots = allocate<Bank>(fields);
    {
        const auto table = pair_transform::roots();
        check(cudaMemcpy(roots,table.data(),fields*sizeof(Bank),cudaMemcpyHostToDevice));
    }
    auto* work = allocate<U>(words);
    auto* alarm = allocate<U>(1);
    U* image[] = {allocate<U>(words),allocate<U>(words),allocate<U>(words)};
    U* start[] = {allocate<U>(words),allocate<U>(words)};
    uint16_t* draws[] = {allocate<uint16_t>(length),allocate<uint16_t>(length)};
    std::mt19937 random(20261221701ULL & 0xffffffffu);
    std::vector<uint16_t> table(length);
    for (auto* dst : draws) {
        for (auto& v : table) v = uint16_t(8*(random()&8191)+4);
        check(cudaMemcpy(dst,table.data(),length*sizeof(uint16_t),cudaMemcpyHostToDevice));
    }
    oracle({image[0],work,roots,draws[0]});

    const auto match = [&](U expected) {
        check(cudaMemset(alarm,0,sizeof(U)));
        compare<<<words/256,256>>>(image[0],image[1],image[2],alarm);
        check(cudaGetLastError());
        U mask = ~0u;
        check(cudaMemcpy(&mask,alarm,sizeof(U),cudaMemcpyDeviceToHost));
        require(mask==expected,"chain mismatch mask");
    };
    static_assert(sizeof(exponent_bits)==1218 && exponent_bits[0]=='1');
    U multipliers[33], prefix = 1;
    for (int i=0; i<28; ++i) {
        const U bit = exponent_bits[i+1]-'0';
        multipliers[i] = 1+2*bit;
        prefix = (prefix<<1)|bit;
    }
    // With B=512S and B^n=-1, the last digit -3S represents witness 3 / 512.
    for (int phase=0; phase<2; ++phase) {
        check(cudaMemset(start[phase],0,bytes));
        for (int j=0; j<fields; ++j)
            check(cudaMemcpy(start[phase]+(j+1)*length-1,witness+j,sizeof(U),cudaMemcpyHostToDevice));
        for (int arm=0; arm<3; ++arm) {
            check(cudaMemcpy(image[arm],start[phase],bytes,cudaMemcpyDeviceToDevice));
            shift_segment::advance({image[arm],work,roots,draws[phase]},multipliers,28,arm==1);
        }
        match(0);
        check(cudaMemcpy(start[phase],image[0],bytes,cudaMemcpyDeviceToDevice));
    }
    const auto damage = [&](U* address, U flag) {
        U saved;
        check(cudaMemcpy(&saved,address,sizeof(U),cudaMemcpyDeviceToHost));
        const U bad = saved^1u;
        check(cudaMemcpy(address,&bad,sizeof(U),cudaMemcpyHostToDevice));
        match(flag);
        check(cudaMemcpy(address,&saved,sizeof(U),cudaMemcpyHostToDevice));
        match(0);
    };
    damage(image[0],3);
    damage(image[1]+4096,1);
    damage(image[2]+5*length+247,2);
    damage(image[1]+words-1,1);
    std::printf("CHAIN START %08X 28 %d 4\n",prefix,words);

    GpuSensor sensor;
    constexpr char orders[][4] = {"CRD","CDR","RCD","RDC","DCR","DRC"};
    int cursor[2] = {};
    int matched = 0;
    for (int round=0; round<6; ++round) {
        for (int pass=0; pass<2; ++pass) {
            const int phase = pass^(round&1);
            const int count = phase ? 32 : 33;
            sensor.sample(round,phase);
            for (int part=0; part<6; ++part) {
                const int offset = cursor[phase];
                int triples = 0;
                for (int i=0; i<count; ++i) {
                    const bool triple = !phase && exponent_bits[29+offset+i]=='1';
                    multipliers[i] = triple ? 3 : 1;
                    triples += triple;
                }
                const char* order = orders[(part+round)%6];
                double ms[3] = {};
                for (int j=0; j<3; ++j) {
                    const int arm = order[j]=='C' ? 0 : (order[j]=='R' ? 1 : 2);
                    check(cudaMemcpy(image[arm],start[phase],bytes,cudaMemcpyDeviceToDevice));
                    const Buffers engine{image[arm],work,roots,draws[phase]};
                    ms[arm] = count*shift_segment::measure(engine,multipliers,count,arm==1);
                }
                match(0);
                check(cudaMemcpy(start[phase],image[0],bytes,cudaMemcpyDeviceToDevice));
                cursor[phase] += count;
                ++matched;
                std::printf("CHAIN %d %c %d %s %d %d %d %.9f %.9f %.9f\n",
                            round,phase ? 'P' : 'M',part,order,offset,count,triples,ms[0],ms[1],ms[2]);
            }
        }
    }
    for (auto* p : draws) check(cudaFree(p));
    for (auto* p : start) check(cudaFree(p));
    for (auto* p : image) check(cudaFree(p));
    check(cudaFree(alarm));
    check(cudaFree(work));
    check(cudaFree(roots));
    std::printf("CHAIN END %d %d %d %d\n",matched,cursor[0],cursor[1],2*matched);
}
} // namespace

int main() {
    try {
        trial();
        std::puts("PASS SHIFT CHAIN");
    } catch (const std::exception& error) {
        std::fprintf(stderr,"%s\n",error.what());
        return 1;
    }
}
