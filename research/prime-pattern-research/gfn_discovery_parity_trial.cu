// Complete shifted-witness chains with independent controls of the parity map.
#include "gfn_discovery_parity_segment.cuh"
#include "gfn_discovery_parity_oracle.h"
#include <cstdio>
#include <cstring>
#include <dlfcn.h>
#include <random>
#include <vector>

namespace {
using U = unsigned;
using parity_segment::Buffers;
using pair_transform::Bank;
namespace ref = parity_oracle;
constexpr int length = pair_transform::size, fields = pair_transform::fields;
constexpr int words = length*fields;
constexpr size_t bytes = sizeof(U)*words;
static_assert(words==23068672 && ref::n==length);

void check(cudaError_t status) { parity_segment::checked(status); }
void require(bool condition, const char* reason) {
    if (!condition) throw std::runtime_error(reason);
}

#include "parity_schedule.h"
#include "gfn_warp_sensor.cuh"

template<class T>
T* allocate(size_t count) {
    T* pointer = nullptr;
    check(cudaMalloc(reinterpret_cast<void**>(&pointer), sizeof(T)*count));
    return pointer;
}

__global__ void compare(const U* c, const U* r, const U* d, const uint8_t* a,
                        const uint8_t* b, const uint8_t* e, U* alarm) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    U flag = U(c[i]!=r[i]) | (U(c[i]!=d[i])<<1);
    if (i<length) {
        flag |= U(a[i]!=b[i]) | (U(a[i]!=e[i])<<1);
        flag |= U((a[i]|b[i]|e[i])>1)<<2;
    }
    if (flag) atomicOr(alarm,flag);
}

void oracle(Buffers engine, bool cooperative) {
    std::vector<U> host(words);
    std::vector<uint8_t> bits(length);
    for (int j=0; j<fields; ++j) {
        require(ref::prime[j]==oriented::primes[j],"field order");
        for (int i=0; i<length; ++i) {
            bits[i] = i>=ref::r;
            const auto x = ref::initial[j][bits[i]];
            host[j*length+i] = U((i+j)%2 ? x-ref::prime[j] : x);
        }
    }
    check(cudaMemcpy(engine.input,host.data(),bytes,cudaMemcpyHostToDevice));
    check(cudaMemcpy(engine.parity,bits.data(),length,cudaMemcpyHostToDevice));
    check(cudaMemset(engine.next,255,length));
    const U multipliers[] = {1,3};
    parity_segment::advance(engine,multipliers,2,cooperative);
    // After two swaps the inactive plane must still contain the odd first carry.
    check(cudaMemcpy(bits.data(),engine.next,length,cudaMemcpyDeviceToHost));
    int odd = 0;
    for (int i=0; i<length; ++i) {
        require(bits[i]==(ref::first_digit(i)&1),"first carry parity");
        odd += bits[i];
    }
    require(odd==ref::r,"first carry population");
    check(cudaMemcpy(host.data(),engine.input,bytes,cudaMemcpyDeviceToHost));
    check(cudaMemcpy(bits.data(),engine.parity,length,cudaMemcpyDeviceToHost));
    for (int i=0; i<length; ++i) {
        const auto digit = ref::second_digit(i);
        require((digit&1)==bits[i],"oracle parity");
        for (int j=0; j<fields; ++j) {
            const int64_t q = ref::prime[j], x = int32_t(host[j*length+i]);
            require(std::abs(x)<q && (int64_t(digit%q)*ref::scale[j]-x)%q==0,"oracle word");
        }
    }
    std::printf("ORACLE %d %d %d\n",words,length,odd);
}

void check_witness(Buffers& engine, uint16_t last_draw) {
    static_assert(exponent_bits[1]=='0' && witness_parity==1);
    const U multiplier = 1;
    parity_segment::advance(engine,&multiplier,1,false);
    std::vector<U> host(words);
    std::vector<uint8_t> bits(length);
    check(cudaMemcpy(host.data(),engine.input,bytes,cudaMemcpyDeviceToHost));
    check(cudaMemcpy(bits.data(),engine.parity,length,cudaMemcpyDeviceToHost));
    // Squaring 3/d gives digits [wrap, 0, ..., (d*wrap-9)*S].
    const int wrap = 484*last_draw < 9*65536;
    for (int i=0; i<length; ++i)
        require(bits[i]==(i==length-1 || (i==0 && wrap)),"witness parity");
    for (int j=0; j<fields; ++j) {
        const auto* plane = host.data()+j*length;
        const int64_t q = ref::prime[j], first = int32_t(plane[0]), last = int32_t(plane[length-1]);
        require(std::abs(first)<q && (first-wrap*ref::scale[j])%q==0,"witness wrap");
        for (int i=1; i<length-1; ++i)
            require(plane[i]==0,"witness interior");
        // witness[j] represents -3*S, so clear the denominator by multiplying by 3.
        require(std::abs(last)<q && (3*last+(484LL*wrap-9)*witness[j])%q==0,"witness last");
    }
    std::printf("WITNESS %d %d\n",int(last_draw),wrap);
}

void trial() {
    int ordinal = 0;
    cudaDeviceProp device{};
    check(cudaGetDevice(&ordinal));
    check(cudaGetDeviceProperties(&device,ordinal));
    std::printf("DEVICE %s %d.%d %d %d\n",device.name,device.major,device.minor,
                device.multiProcessorCount,int(device.cooperativeLaunch));
    require(!std::strcmp(device.name,"Tesla T4"),"expected T4");
    parity_segment::resources();
    auto* roots = allocate<Bank>(fields);
    {
        const auto table = pair_transform::roots();
        check(cudaMemcpy(roots,table.data(),fields*sizeof(Bank),cudaMemcpyHostToDevice));
    }
    auto* work = allocate<U>(words);
    auto* alarm = allocate<U>(1);
    U* start[2];
    uint8_t* start_bits[2];
    uint16_t* draws[2];
    constexpr uint16_t last_draw[] = {1212,1220};
    std::mt19937 random(uint32_t(20261221951ULL));
    std::vector<uint16_t> table(length);
    for (int phase=0; phase<2; ++phase) {
        start[phase] = allocate<U>(words);
        start_bits[phase] = allocate<uint8_t>(length);
        draws[phase] = allocate<uint16_t>(length);
        for (auto& x : table) x = uint16_t(8*(random()&8191)+4);
        table.back() = last_draw[phase];
        check(cudaMemcpy(draws[phase],table.data(),length*sizeof(uint16_t),cudaMemcpyHostToDevice));
    }
    Buffers arms[3];
    for (auto& arm : arms)
        arm = {allocate<U>(words),work,roots,draws[0],allocate<uint8_t>(length),allocate<uint8_t>(length)};
    oracle(arms[0],false);
    oracle(arms[1],true);
    const auto restore = [&](Buffers& arm, int phase) {
        arm.draws = draws[phase];
        check(cudaMemcpy(arm.input,start[phase],bytes,cudaMemcpyDeviceToDevice));
        check(cudaMemcpy(arm.parity,start_bits[phase],length,cudaMemcpyDeviceToDevice));
        check(cudaMemset(arm.next,255,length));
    };
    const auto match = [&](U expected) {
        check(cudaMemset(alarm,0,sizeof(U)));
        compare<<<words/256,256>>>(arms[0].input,arms[1].input,arms[2].input,
                                  arms[0].parity,arms[1].parity,arms[2].parity,alarm);
        check(cudaGetLastError());
        U mask = ~0u;
        check(cudaMemcpy(&mask,alarm,sizeof(U),cudaMemcpyDeviceToHost));
        require(mask==expected,"image or parity disagreement");
    };
    const auto commit = [&](int phase) {
        match(0);
        check(cudaMemcpy(start[phase],arms[0].input,bytes,cudaMemcpyDeviceToDevice));
        check(cudaMemcpy(start_bits[phase],arms[0].parity,length,cudaMemcpyDeviceToDevice));
    };
    static_assert(sizeof(exponent_bits)==1218 && exponent_bits[0]=='1');
    U multipliers[33], prefix = 1;
    for (int i=0; i<28; ++i) {
        const U bit = exponent_bits[i+1]-'0';
        multipliers[i] = 1+2*bit;
        prefix = (prefix<<1)|bit;
    }
    for (int phase=0; phase<2; ++phase) {
        check(cudaMemset(start[phase],0,bytes));
        check(cudaMemset(start_bits[phase],0,length));
        check(cudaMemset(start_bits[phase]+length-1,witness_parity,1));
        for (int j=0; j<fields; ++j)
            check(cudaMemcpy(start[phase]+(j+1)*length-1,witness+j,sizeof(U),cudaMemcpyHostToDevice));
        restore(arms[0],phase);
        check_witness(arms[0],last_draw[phase]);
        for (int j=0; j<3; ++j) {
            restore(arms[j],phase);
            parity_segment::advance(arms[j],multipliers,28,j==1);
        }
        commit(phase);
    }
    const auto damage = [&](auto* address, U flag) {
        uint8_t saved;
        check(cudaMemcpy(&saved,address,1,cudaMemcpyDeviceToHost));
        check(cudaMemset(address,saved^1,1));
        match(flag);
        check(cudaMemset(address,saved,1));
        match(0);
    };
    damage(arms[0].input,3);
    damage(arms[1].input+4096,1);
    damage(arms[2].input+5*length+247,2);
    damage(arms[1].input+words-1,1);
    damage(arms[0].parity,3);
    damage(arms[1].parity+length/2,1);
    damage(arms[2].parity+length-1,2);
    std::printf("CHAIN START %08X 28 %d %d 7\n",prefix,words,length);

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
                    restore(arms[arm],phase);
                    ms[arm] = count*parity_segment::measure(arms[arm],multipliers,count,arm==1);
                }
                commit(phase);
                cursor[phase] += count;
                ++matched;
                std::printf("CHAIN %d %c %d %s %d %d %d %.9f %.9f %.9f\n",
                            round,phase ? 'P' : 'M',part,order,offset,count,triples,ms[0],ms[1],ms[2]);
            }
        }
    }
    for (auto* p : draws) check(cudaFree(p));
    for (auto* p : start) check(cudaFree(p));
    for (auto* p : start_bits) check(cudaFree(p));
    for (auto& arm : arms) {
        check(cudaFree(arm.input));
        check(cudaFree(arm.parity));
        check(cudaFree(arm.next));
    }
    check(cudaFree(alarm));
    check(cudaFree(work));
    check(cudaFree(roots));
    std::printf("CHAIN END %d %d %d %d\n",matched,cursor[0],cursor[1],2*matched);
}
} // namespace

int main() {
    try {
        trial();
        std::puts("PASS PARITY CHAIN");
    } catch (const std::exception& error) {
        std::fprintf(stderr,"%s\n",error.what());
        return 1;
    }
}
