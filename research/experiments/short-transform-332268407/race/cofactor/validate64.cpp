#define main interval_entry
#include "factor_interval_montgomery.cpp"
#undef main
#include <random>

static Word ordinary(Word q, uint32_t p) {
    Word x = 1, b = (q >> 1) + 1;
    while (p) {
        if (p & 1) x = Wide(x)*b % q;
        b = Wide(b)*b % q;
        p >>= 1;
    }
    return x;
}

int main() {
    std::mt19937_64 rng(1037447);
    unsigned checked = 0;
    for (uint32_t p : {131u, 157u, 332268407u, 335099839u, 1000000007u, 2147483647u}) {
        const SmallPowers power(p);
        for (int i = 0; i < 4096; ++i) {
            std::array<Wide,lanes> q = {rng()|1, UINT64_MAX-Word(2*i),
                    (Word(1)<<63)-1-Word(2*i), Word(16385+2*i)};
            std::array<Wide,lanes> out{};
            power.compute(q,out);
            for (unsigned j = 0; j < lanes; ++j) {
                if (out[j] != ordinary(q[j],p)) throw std::runtime_error("power mismatch");
                ++checked;
            }
        }
    }
    printf("PASS %u direct powers\n",checked);
}
