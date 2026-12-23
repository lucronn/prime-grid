// Count d and 6d+1 smooth at the same bound, without storing a list of labels.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <vector>

using Word = uint32_t;
constexpr Word smooth = 65536;
constexpr Word end_d = 1u<<27;
constexpr Word block = 1u<<16;

struct Strike {
    Word p, x, y;
};

static std::vector<Strike> strikes(Word residue) {
    std::vector<Strike> out;
    std::vector<bool> composite(smooth+1);
    for (uint64_t p=2; p<=smooth; ++p) {
        if (composite[p]) continue;
        for (uint64_t k=p*p; k<=smooth; k+=p) composite[k] = true;
        if (p < 5) continue;
        uint64_t inv = ((p%6 == 1 ? 5 : 1)*p + 1)/6;
        Word x = (p-residue*inv%p)%p;
        Word y = (x+p-inv*inv%p)%p;
        assert((6*x+residue)%p == 0 && (36*y+6*residue+1)%p == 0);
        out.push_back({Word(p),x,y});
    }
    return out;
}

static void strip(std::vector<Word>& values, Word start, Word p) {
    for (Word i=start; i<values.size(); i+=p) {
        Word val = values[i]/p;
        while (val%p == 0) val /= p;
        values[i] = val;
    }
}

int main() {
    std::clock_t start = std::clock();
    Word total = 0;
    Word largest = 0;
    std::array<Word,2> counts{};
    for (Word residue : {1u,5u}) {
        const auto schedule = strikes(residue);
        const Word end = (end_d+5-residue)/6;
        Word count = 0;
        std::vector<Word> x(block), y(block);
        for (Word first=0; first<end; first+=block) {
            Word size = std::min(block,end-first);
            x.resize(size);
            y.resize(size);
            for (Word i=0; i<size; ++i) {
                x[i] = 6*(first+i)+residue;
                y[i] = 6*x[i]+1;
            }
            for (const auto& item : schedule) {
                Word p = item.p;
                Word off = first%p;
                strip(x,(item.x+p-off)%p,p);
                strip(y,(item.y+p-off)%p,p);
            }
            for (Word i=0; i<size; ++i) {
                Word d = 6*(first+i)+residue;
                bool both = x[i]==1 && y[i]==1;
                if (d < (1u<<18) || d%262147 == 0 || (both && count%131072 == 0))
                    std::printf("probe %u %d\n",d,int(both));
                if (both) largest = std::max(largest,d);
                count += both;
            }
        }
        counts[residue/4] = count;
        total += count;
    }
    std::printf("counts %u %u %u %u cpu %.4f\n",counts[0],counts[1],total,largest,
                double(std::clock()-start)/CLOCKS_PER_SEC);
}
