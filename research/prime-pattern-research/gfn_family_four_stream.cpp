// Generate screening primes on the host, then replay the unchanged grid join.
#define FOUR_WAVE_SERIAL
#include "gfn_family_four_wave.cuh"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <map>
#include <numeric>

namespace {
using namespace four_wave;
using Byte = unsigned char;
using Clock = std::chrono::steady_clock;
constexpr U width = four_gate::width;
constexpr U max_blocks = 512;
constexpr U capacity = 1u << 19;
static Hit records[capacity];
static Plan plan;
static W positions[16*width];
static Byte mask[max_blocks*width/8];

void require(bool ok) {
    if (!ok) throw std::runtime_error("invalid progression comparison");
}

struct Time {
    std::clock_t cpu = std::clock();
    Clock::time_point wall = Clock::now();
};

template<class T>
void emit(const T* data, size_t count) {
    require(std::fwrite(data, sizeof(T), count, stdout)==count);
}

void elapsed(Time start, Time finish) {
    const double times[] = {
        double(finish.cpu-start.cpu)/CLOCKS_PER_SEC,
        std::chrono::duration<double>(finish.wall-start.wall).count()
    };
    emit(times, 2);
}

U halve(U x, U odd) {
    return (x + (x&1)*odd)/2;
}

struct Strike {
    U prime, residue;
};

class Sieve {
    static constexpr U period = 3*5*7*11*13;
    Byte wheel[period];
    std::vector<Strike> rows;

public:
    explicit Sieve(U bits) {
        require(bits==13 || bits==16 || bits==18 || bits==20 || bits==22);
        const U limit = 1u << bits;
        std::vector<Byte> composite(limit);
        std::memset(wheel, 255, sizeof(wheel));
        for (U p=3; p<limit; p+=2) {
            if (composite[p]) continue;
            if (W(p)*p<limit)
                for (U j=p*p; j<limit; j+=2*p) composite[j] = 1;
            U r = p-1;
            for (int i=0; i<24; ++i) r = halve(r, p);
            require(((W(r)<<24)+1)%p==0);
            if (period%p==0) {
                for (U j=r; j<8*period; j+=p) wheel[j/8] &= ~(1u<<(j%8));
            } else {
                rows.push_back({p,r});
            }
        }
    }

    void fill(W start, U size) const {
        // Byte i starts at t = 8*i in the odd wheel period.
        U phase = start%period;
        for (int i=0; i<3; ++i) phase = halve(phase, period);
        for (U offset=0; offset<size/8; phase=0) {
            const U n = std::min(period-phase, size/8-offset);
            std::memcpy(mask+offset, wheel+phase, n);
            offset += n;
        }
        for (const auto& row : rows) {
            const U p = row.prime;
            const U mod = start%p;
            const U first = row.residue+(mod>row.residue ? p : 0)-mod;
            for (U j=first; j<size; j+=p) mask[j/8] &= ~(1u<<(j%8));
        }
    }
};

enum Mode : U { Audit, Pilot, Complete, MaskOnly };
static std::map<U,Sieve> sieves;

void measure(const std::vector<uint4>& rows, W start, U blocks, U bits, U mode) {
    four_gate::require_range(start, blocks);
    require(mode<=MaskOnly && blocks<=max_blocks);
    require(mode==MaskOnly ? bits!=0 : blocks<=16);
    const U size = blocks*width;
    const Time setup;
    const Sieve* sieve = bits ? &sieves.try_emplace(bits, bits).first->second : nullptr;
    const Time ready;
    U counts[16]{}, kept = 0, used = 0;
    Output out{};
    const Time begin;
    if (sieve) {
        sieve->fill(start, size);
        if (mode!=MaskOnly) {
            for (U i=0; i<size/8; i+=sizeof(W)) {
                W live;
                std::memcpy(&live, mask+i, sizeof(live));
                kept += __builtin_popcountll(live);
                while (live) {
                    const W t = start+8*i+__builtin_ctzll(live);
                    if (four_gate::passes(t)) positions[used++] = t;
                    live &= live-1;
                }
            }
        }
    } else {
        for (blockIdx.x=0; blockIdx.x<blocks; ++blockIdx.x)
            four_gate::gate(rows.data(), U(rows.size()), start, counts, &used, positions, size);
        kept = std::accumulate(counts, counts+blocks, 0u);
    }
    const Time middle;
    require(used<=kept && kept<=size);
    if (mode==Complete) {
        for (blockIdx.x=0; blockIdx.x<used; ++blockIdx.x)
            screen<320>(positions, &plan, 20, &out, records, capacity, 0, nullptr);
        require(!out.errors && out.hits<=capacity && out.hits<=out.checks);
    }
    const Time finish;
    const W values[] = {start, blocks, bits, mode, kept, used, out.checks, out.hits};
    emit(values, 8);
    elapsed(setup, ready);
    elapsed(begin, middle);
    elapsed(begin, finish);
    emit(positions, used);
    emit(records, out.hits);
    if (sieve && (mode==Audit || mode==MaskOnly)) emit(mask, size/8);
}
} // namespace

int main() {
    require(std::fread(&plan, sizeof(plan), 1, stdin)==1);
    const auto rows = four_gate::mask_rows();
    W t;
    U args[3];
    while (std::fread(&t, sizeof(t), 1, stdin)==1) {
        require(std::fread(args, sizeof(U), 3, stdin)==3);
        measure(rows, t, args[0], args[1], args[2]);
    }
    return std::feof(stdin) && std::fflush(stdout)==0 ? 0 : 1;
}
