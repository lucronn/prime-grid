// Each mask bit corresponds to a different starting number at the same grid width.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <vector>

using U = std::uint64_t;
constexpr int step = 30030;
constexpr int limit = 719;

struct Filter {
    int prime;
    std::vector<U> accept;
};

bool prime(int p) {
    for (int d=2; d*d<=p; ++d)
        if (p%d == 0) return false;
    return p>1;
}

int main(int argc, char** argv) {
    assert(argc == 4);
    int length = std::atoi(argv[1]);
    int alternative = std::atoi(argv[2]);
    U high = std::strtoull(argv[3], nullptr, 10);
    assert(length >= 13 && length <= 15);
    assert(high >= 1000000 && high <= 20000000000000ULL);
    U last = high-(length-1)*step;
    std::vector<int> wheel = {2,3,5,7,17,19,23,alternative ? 13 : 11,alternative ? 31 : 29};
    U period = 1;
    std::vector<U> residues{0};
    for (int p : wheel) {
        std::vector<bool> allow(p,true);
        for (int i=0; i<length; ++i) allow[(p-(i*step)%p)%p] = false;
        std::vector<U> next;
        for (int j=0; j<p; ++j) {
            for (U r : residues) {
                U n = r+period*j;
                if (allow[n%p]) next.push_back(n);
            }
        }
        residues.swap(next);
        period *= p;
    }
    assert(std::is_sorted(residues.begin(), residues.end()) && residues.back()<period);
    // Filter the remaining primes in increasing order, testing a full word at once.
    std::vector<Filter> filters;
    for (int p=2; p<=limit; ++p) {
        if (!prime(p) || period%p == 0) continue;
        Filter f{p, std::vector<U>(p, ~U(0))};
        for (int j=0; j<64; ++j)
            for (int i=0; i<length; ++i)
                f.accept[(p-(period*j+i*step)%p)%p] &= ~(U(1)<<j);
        filters.push_back(f);
    }
    std::fprintf(stderr,"Period %llu, admissible residues %zu\n",
                 static_cast<unsigned long long>(period),residues.size());
    for (U base=0; base<=last; base+=period*64) {
        for (U r : residues) {
            U start = base+r;
            if (start>last) break;
            int count = int(std::min<U>(64,(last-start)/period+1));
            U bits = ~U(0) >> (64-count);
            if (start<=limit) bits &= ~U(1);
            for (const auto& f : filters) {
                bits &= f.accept[start%f.prime];
                if (!bits) break;
            }
            while (bits) {
                U value = start+period*__builtin_ctzll(bits);
                assert(std::fwrite(&value,sizeof(value),1,stdout)==1);
                bits &= bits-1;
            }
        }
    }
}
