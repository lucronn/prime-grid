// Necessary conditions for odd tau(N)/2 on N=1+(2j+1)*2^m.
// Emit two bitmaps. The first marks possible raw hits. The second marks
// candidates with no known divisor below the trial bound.
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Bitmap = std::vector<uint64_t>;

uint64_t pow_mod(uint64_t a, uint32_t exponent, uint64_t n) {
    uint64_t result = 1;
    while (exponent) {
        if (exponent & 1) result = result*a % n;
        a = a*a % n;
        exponent >>= 1;
    }
    return result;
}

// For odd n, solve 2j+1 = -2^(-m) mod n.
uint64_t root(uint64_t n, uint32_t m) {
    uint64_t twice = n-1-pow_mod((n+1)/2, m, n);
    return (twice + (twice%2)*n)/2;
}

struct QuadraticCheck {
    uint32_t modulus;
    std::vector<int> character;
    std::vector<int> n_character;
    int q_character = 0;

    QuadraticCheck(uint32_t p, uint32_t m)
        : modulus(p), character(p, -1), n_character(p) {
        for (uint32_t r=1; r<p; ++r) character[r*r%p] = 1;
        character[0] = 0;
        uint32_t multiplier = pow_mod(2,m,p);
        for (uint32_t r=0; r<p; ++r)
            n_character[r] = character[(1+(2*r+1)*multiplier)%p];
    }
};

bool nonsquare(const std::vector<QuadraticCheck>& tests, uint32_t j) {
    for (const auto& test : tests)
        if (test.q_character * test.n_character[j%test.modulus] == -1)
            return true;
    return false;
}

int main(int argc, char** argv) {
    if (argc != 4) return 1;
    const unsigned m = std::stoul(argv[1]);
    const unsigned width = std::stoul(argv[2]);
    const unsigned bound = std::stoul(argv[3]);
    if (width<6 || width>27 || m<width+4 || bound>65536 || bound<5)
        throw std::runtime_error("incorrect range");
    const uint32_t count = 1u << width;
    Bitmap possible(count/64,~uint64_t(0)), rough = possible;
    std::vector<bool> composite(bound+1);
    std::vector<QuadraticCheck> tests;
    for (uint32_t p=3; p<=bound; p+=2) {
        if (composite[p]) continue;
        for (uint64_t k=uint64_t(p)*p; k<=bound; k+=2*p) composite[k]=true;
        if (p<=313) tests.emplace_back(p,m);
    }
    uint32_t unproved = 0;
    for (uint32_t q=3; q<=bound; q+=2) {
        if (composite[q]) continue;
        // In the small controls a trial prime must be a proper divisor.
        if (m<32 && q>=(uint64_t(1)<<m)+1) break;
        uint64_t q2 = uint64_t(q)*q;
        uint64_t lift = root(q2,m);
        if (q%8==1) {
            for (auto& test : tests) test.q_character = test.character[q%test.modulus];
        }
        for (uint32_t j=lift%q; j<count; j+=q) {
            uint64_t bit = uint64_t(1)<<(j%64);
            rough[j/64] &= ~bit;
            if (!(possible[j/64]&bit) || j%q2==lift) continue;
            // q divides N exactly once. Odd parity forces N/q to be a square.
            if (q%8!=1 || nonsquare(tests,j)) possible[j/64] &= ~bit;
            else ++unproved;
        }
    }
    for (auto array : {&possible,&rough})
        std::cout.write(reinterpret_cast<const char*>(array->data()),array->size()*8);
    std::cerr << unproved << '\n';
    return !std::cout;
}
