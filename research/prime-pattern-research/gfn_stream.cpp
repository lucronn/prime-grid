// Two independent small-modulus controls for the actual Euler bit schedule.
#include <cstdint>

using Word = std::uint32_t;
using Wide = std::uint64_t;

// Position counts MSB-first bits including padding. The suffix after
// byte_count is implicit. Products including the tripling fit in uint64_t.
extern "C" Wide transition(Wide states, const unsigned char* bytes, Word byte_count,
                           Word position, Word count) {
    Wide x = states >> 32;
    Wide y = Word(states);
    for (Word i = position; i < position+count; ++i) {
        const bool triple = i/8 < byte_count && (bytes[i/8] & (128u >> (i%8)));
        const Word multiplier = triple ? 3 : 1;
        x = (x*x*multiplier) % 1000000007u;
        y = (y*y*multiplier) % 1000000403u;
    }
    return (x << 32) | y;
}
