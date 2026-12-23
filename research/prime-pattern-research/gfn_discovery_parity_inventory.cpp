// Pair rows times triple columns. Keep all collisions until the Python
// reader applies the original eligibility and first-owner masks.
#include "../eff-prime-search/quartet_pairs.h"
#include <iostream>
#include <string_view>
#include <vector>

namespace {
using namespace quartet_pairs;
constexpr int width = 2675;
constexpr Word step = 1UL<<22;
using Triple = std::array<int,3>;
using Side = std::array<Triple,width>;

struct Grid {
    Axis atoms;
    Side columns, rows;

    Grid() {
        for (auto& v : atoms)
            require(bool(std::cin>>v) && v && v<(1UL<<31),"invalid input factor");
        for (Side* side : {&columns,&rows})
            for (auto& triple : *side)
                for (auto& index : triple)
                    require(bool(std::cin>>index) && index>=0 && index<count-1,"atom index");
    }

    Wide value(const Triple& indices) const {
        return Wide(atoms[indices[0]])*atoms[indices[1]]*atoms[indices[2]];
    }

    void scan(Word q) const {
        const ScaledProduct multiply(q);
        const Word one = (Wide(1)<<64)%q;
        Axis raised;
        for (int j=0; j<count; ++j) {
            Word x = Wide(atoms[j])*one%q;
            for (int t=0; t<21; ++t) x = multiply(x,x);
            raised[j] = multiply(x,1);
        }
        const Powers powers(raised,q);
        const auto key = [&](const Axis& axis, const Triple& t) {
            // Two scaled products on each side leave the same unit.
            return multiply(multiply(axis[t[0]],axis[t[1]]),axis[t[2]]);
        };
        std::array<int,buckets> head;
        head.fill(-1);
        std::array<int,width> link;
        std::array<Word,width> target;
        for (int j=width-1; j>=0; --j) {
            target[j] = q-key(powers.inverse,columns[j]);
            const int slot = bucket(target[j]);
            link[j] = head[slot];
            head[slot] = j;
        }
        std::vector<Index> hits;
        for (int i=0; i<width; ++i) {
            const Word y = key(powers.forward,rows[i]);
            for (int j=head[bucket(y)]; j>=0; j=link[j]) {
                if (target[j]!=y) continue;
                // Each axis fits in 93 bits. Reduce before multiplying axes.
                Word z = ((value(rows[i])%q)*(value(columns[j])%q))%q;
                for (int t=0; t<21; ++t) z = Wide(z)*z%q;
                require(z==q-1,"whole-base disagreement");
                hits.push_back(i*width+j);
            }
        }
        const Index size = hits.size();
        std::cout.write(reinterpret_cast<const char*>(&size),sizeof(size));
        if (size) std::cout.write(reinterpret_cast<const char*>(hits.data()),size*sizeof(Index));
    }
};
} // namespace

int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    const bool band41 = argc == 2 && std::string_view(argv[1]) == "--band41";
    const bool band42 = argc == 2 && std::string_view(argv[1]) == "--band42";
    require(argc == 1 || band41 || band42, "expected no arguments, --band41 or --band42");
    const Grid grid;
    const Word limit = 1UL << (band42 ? 42 : band41 ? 41 : 40);
    Word prior = argc == 1 ? 1UL<<32 : limit/2;
    Word q;
    while (std::cin>>q) {
        require(prior<q && q<limit && q%step==1,"progression order");
        grid.scan(q);
        prior = q;
    }
    require(std::cin.eof() && std::cout,"incomplete stream");
}
