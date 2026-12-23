// Independently reconstruct both masks. Divide each progression member by
// its small factors, then perform the trial sieve using inverse powers.
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

constexpr int count = 1<<27;
constexpr int bound = 1<<20;
constexpr int block = 1<<16;
constexpr int m = 332192752;

static int inverse(int a, int p) {
    int64_t r = p, s = a, u = 0, v = 1;
    while (s) {
        int64_t q = r/s;
        r -= q*s;
        u -= q*v;
        std::swap(r, s);
        std::swap(u, v);
    }
    if (r != 1) throw std::runtime_error("nonunit");
    return (u%p+p)%p;
}

static int power(int a, int n, int p) {
    int64_t x = 1;
    for (int bit = 1<<28; bit; bit >>= 1) {
        x = x*x%p;
        if (n & bit) x = x*a%p;
    }
    return x;
}

static bool selected(const std::vector<uint8_t> &data, int j) {
    return data[j/8] & (1U<<(j%8));
}

int main() {
    std::ifstream input("candidates.bits", std::ios::binary);
    std::vector<uint8_t> mask(count/4);
    if (!input.read(reinterpret_cast<char*>(mask.data()), mask.size()) || input.peek()!=EOF)
        throw std::runtime_error("wrong bitmap size");
    std::vector<bool> composite(count+1);
    std::vector<uint8_t> hit(count/8);
    std::vector<int> small;
    unsigned primes = 0;
    for (int p = 2; p <= count; ++p) {
        if (composite[p]) continue;
        ++primes;
        if (p <= count/p)
            for (int v = p*p; v <= count; v += p) composite[v] = true;
        if (int64_t(p)*p < 6*count) small.push_back(p);
        if (p < 7) continue;
        // Solve 6j+1 = -2^(-m)*5^(-24) mod p.
        int64_t y = power((p+1)/2, m, p);
        y = y*power(inverse(5,p), 24, p)%p;
        int start = (p-1-y)*inverse(6,p)%p;
        for (int j = start; j < count; j += p)
            hit[j/8] |= 1U << (j%8);
    }
    unsigned eligible = 0, survivors = 0;
    uint64_t sum = 0;
    std::vector<int> rest(block);
    for (int offset = 0; offset < count; offset += block) {
        for (int j = 0; j < block; ++j)
            rest[j] = 6*(offset+j)+1;
        for (int p : small) {
            if (p < 5) continue;
            int first = int64_t(p-1-(6*offset%p))*inverse(6,p)%p;
            for (int j = first; j < block; j += p) {
                if (rest[j] < 0) continue;
                int part = 1;
                while (rest[j]%p == 0) {
                    rest[j] /= p;
                    part *= p;
                }
                if (part > bound) rest[j] = -1;
            }
        }
        for (int j = 0; j < block; ++j) {
            int k = offset+j;
            bool ok = rest[j] > 0 && rest[j] <= bound;
            bool keep = ok && !selected(hit, k);
            if (ok != selected(mask,k) || keep != selected(mask,k+count))
                throw std::runtime_error("mask mismatch");
            eligible += ok;
            survivors += keep;
            if (keep) sum += 6*k+1;
        }
    }
    std::cout << primes << " " << eligible << " " << survivors << " " << sum << "\n";
}
