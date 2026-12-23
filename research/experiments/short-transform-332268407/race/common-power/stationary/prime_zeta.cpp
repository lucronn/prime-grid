// Reconstruct the k=24 prefix by a divisor transform over one prime at a time.
// The all-ones input adds the odd-square correction after the transform.
#include <cstdint>
#include <iostream>
#include <vector>

using Word = uint64_t;
using Bits = std::vector<Word>;

static bool bit(const Bits& data, unsigned i) {
    return (data[i/64] >> (i%64)) & 1;
}

static void mark(Bits& data, unsigned i) {
    data[i/64] |= Word(1) << (i%64);
}

int main() {
    constexpr unsigned D = 1u << 24, modulus = 4*D;
    constexpr unsigned count = 1u << 27, stop = 2*count;
    Bits kernel(D/64), values(count/64), composite(count/64);
    if (!std::cin.read(reinterpret_cast<char*>(kernel.data()), D/8)) return 1;
    for (unsigned j=0; j<count; ++j) {
        unsigned residue = (2*j+1) % modulus;
        if (residue > modulus/2) residue = modulus-residue;
        if (!bit(kernel, residue/2)) mark(values,j);
    }
    for (unsigned p=3; p<stop; p+=2) {
        if (bit(composite,p/2)) continue;
        if (uint64_t(p)*p < stop) {
            for (unsigned n=p*p; n<stop; n+=2*p) mark(composite,n/2);
        }
        // Ascending order passes each newly added term on to higher powers of p.
        for (unsigned j=0, k=p/2; k<count; ++j, k+=p) {
            values[k/64] ^= Word(bit(values,j)) << (k%64);
        }
    }
    std::cout.write(reinterpret_cast<const char*>(values.data()), count/8);
    return !std::cout;
}
