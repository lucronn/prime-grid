// Host replay of one-wave shared seed powers using the existing CIOS arithmetic.
#include "gfn_group_seeds.h"
#include <chrono>
#include <cstdio>
#include <cstring>
#include <vector>

namespace {
using namespace grouped;

template<bool Diagonal>
double sample(const std::vector<W>& positions, const Plan& plan, const uint16_t* table,
              std::vector<Keys>& output) {
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    for (size_t i=0; i<positions.size(); ++i)
        generate<Diagonal,false>(positions[i],plan,table,output[i]);
    return std::chrono::duration<double>(Clock::now()-start).count();
}

void benchmark(const std::vector<W>& positions, const Plan& plan, const uint16_t* table) {
    assert(!positions.empty());
    std::vector<Keys> former(positions.size()), revised(positions.size());
    for (int round=-1; round<6; ++round) {
        double a,b;
        if (round%2 == 0) {
            a = sample<false>(positions,plan,table,former);
            b = sample<true>(positions,plan,table,revised);
        } else {
            b = sample<true>(positions,plan,table,revised);
            a = sample<false>(positions,plan,table,former);
        }
        assert(std::memcmp(former.data(),revised.data(),former.size()*sizeof(Keys)) == 0);
        if (round>=0) std::printf("%.9f %.9f\n",a,b);
    }
}
} // namespace

int main(int argc, char** argv) {
    static_assert(sizeof(Digits) == 12);
    const bool diagonal = argc==2 && std::strcmp(argv[1],"--diagonal")==0;
    const bool timing = argc==2 && std::strcmp(argv[1],"--time")==0;
    assert(argc==1 || diagonal || timing);
    Plan plan;
    assert(std::fread(&plan,sizeof(plan),1,stdin) == 1);
    std::vector<uint16_t> table(283076);
    assert(std::fread(table.data(),2,table.size(),stdin) == table.size());
    std::vector<W> positions;
    W k;
    while (std::fread(&k,sizeof(k),1,stdin) == 1) {
        assert(k >= (W(1)<<48) && k < (W(1)<<62));
        if (timing) {
            assert(k < (W(1)<<60));
            positions.push_back(k);
            continue;
        }
        Keys keys;
        const auto stats = diagonal ? generate<true>(k,plan,table.data(),keys)
                                    : generate<false>(k,plan,table.data(),keys);
        assert(std::fwrite(keys.data(),sizeof(Digits),keys.size(),stdout) == keys.size());
        assert(std::fwrite(stats.data(),sizeof(stats),1,stdout) == 1);
    }
    assert(std::feof(stdin));
    if (timing) benchmark(positions,plan,table.data());
}
