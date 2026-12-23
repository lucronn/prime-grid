/* Recover possible squarefree parts from quadratic characters alone.
   Input: pairs (odd prime below 512, quadratic character), one per line.
   Search 2^20 < p < 2^64, p = 7 mod 16, -1024 <= p-b^k < 1024,
   b >= 2, k >= 3. The output contains candidates, not primality claims. */
#include <array>
#include <cstdint>
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>

using Wide = unsigned __int128;
using Mask = std::array<uint64_t, 2>;
constexpr Wide limit = Wide(1) << 64;
constexpr uint64_t cutoff = 1 << 20;
constexpr unsigned radius = 1024;

struct Test {
    unsigned q;
    std::vector<Mask> masks;
    Test(unsigned prime, int target) : q(prime), masks(prime) {
        if (q < 3 || q >= 512 || (target != -1 && target != 1))
            throw std::invalid_argument("bad character");
        for (unsigned i = 2; i*i <= q; ++i)
            if (q%i == 0) throw std::invalid_argument("composite modulus");
        std::vector<int> sign(q,-1);
        sign[0] = 0;
        for (unsigned i = 1; i < q; ++i) sign[i*i%q] = 1;
        for (unsigned start = 0; start < q; ++start) {
            for (unsigned i = 0; i < 128; ++i) {
                if (sign[(start+16*i)%q] == target)
                    masks[start][i/64] |= uint64_t(1) << (i%64);
            }
        }
    }
};

int main() {
    unsigned prime;
    int sign;
    std::vector<Test> tests;
    while (std::cin >> prime >> sign) tests.emplace_back(prime,sign);
    if (tests.size() < 32) throw std::invalid_argument("too few characters");
    uint64_t windows = 0;
    uint64_t slots = 0;
    std::set<uint64_t> matches;
    for (uint64_t b = 2; Wide(b)*b*b < limit+radius; ++b) {
        for (Wide center = Wide(b)*b*b; center < limit+radius; center *= b) {
            if (center+radius <= cutoff) continue;
            Wide start = center-radius+((7-uint64_t(center))&15);
            Mask alive = {UINT64_MAX, UINT64_MAX};
            ++windows;
            if (start <= cutoff || start+16*127 >= limit) {
                for (unsigned i = 0; i < 128; ++i) {
                    Wide value = start+16*i;
                    if (value <= cutoff || value >= limit)
                        alive[i/64] &= ~(uint64_t(1) << (i%64));
                }
            }
            slots += __builtin_popcountll(alive[0])+__builtin_popcountll(alive[1]);
            for (const auto& test : tests) {
                if ((alive[0]|alive[1]) == 0) break;
                const auto& allowed = test.masks[uint64_t(start)%test.q];
                alive[0] &= allowed[0];
                alive[1] &= allowed[1];
            }
            for (unsigned word = 0; word < 2; ++word) {
                for (uint64_t bits = alive[word]; bits; bits &= bits-1) {
                    unsigned i = 64*word+__builtin_ctzll(bits);
                    matches.insert(uint64_t(start+16*i));
                }
            }
        }
    }
    std::cout << windows << ' ' << slots << '\n';
    for (auto p : matches) std::cout << p << '\n';
}
