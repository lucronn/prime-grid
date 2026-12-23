// Trace all nonzero words for the independent sparse convolution check.
#include "gfn_discovery_rotated_square.h"

int main() {
    using namespace rotated_square;
    State state;
    int i, bit;
    while (std::cin >> i >> bit) {
        assert(i>=0 && i<size);
        state.bits[i] = bit;
        for (int j=0; j<fields; ++j) {
            S x;
            std::cin >> x;
            assert(std::cin && -S(primes[j])<x && x<S(primes[j]));
            state.digits[j*size+i] = U(x);
        }
    }
    std::vector<uint16_t> draws(size);
    for (U pos=0; pos<size; ++pos) draws[pos] = 8*((pos*971u+3u)&8191)+4;
    std::vector<U> work(words);
    std::vector<Bank> bank(1);
    square<3>(state,work,bank.data(),draws,true);
    square<1>(state,work,bank.data(),draws,true);
}
