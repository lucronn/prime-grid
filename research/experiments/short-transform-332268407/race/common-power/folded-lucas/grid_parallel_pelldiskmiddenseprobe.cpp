// Read the two binary weights from the same bit packing as the dense sieve.
#include <cassert>
#include <cstdint>
#include <cstring>

using Byte = std::uint8_t;
using Word = std::uint32_t;
using Block = std::uint64_t;

static Block block(const Byte* bytes) {
    Block value;
    std::memcpy(&value, bytes, sizeof(value));
    return value;
}

// A 27-bit word per bucket. Only marked eligible addresses need a ticket.
extern "C" void aggregate(const Byte* marks, const Byte* clean, const Byte* tickets,
                          Word* words, Word size, Word population) {
    assert(size % 64 == 0 && population <= (1u << 24));
    Word base = 0;
    for (Word offset = 0; offset < size / 8; offset += 8) {
        const Block live = block(clean + offset);
        Block marked = block(marks + offset) & live;
        while (marked) {
            const Block bit = marked & -marked;
            const Word rank = base + __builtin_popcountll(live & (bit - 1));
            assert(rank < population);
            const Word ticket = tickets[rank];
            assert(ticket < 24);
            words[ticket >> 2] ^= ((4u | (ticket & 3u)) << 24) | rank;
            marked ^= bit;
        }
        base += __builtin_popcountll(live);
    }
    assert(base == population);
}

// The four residue classes of j have independent 26-bit words.
extern "C" void prefix(const Byte* marks, Word* words, Word size) {
    assert(size % 64 == 0 && size <= (1u << 27));
    for (Word offset = 0; offset < size / 8; offset += 8) {
        Block marked = block(marks + offset);
        while (marked) {
            const Word j = 8 * offset + __builtin_ctzll(marked);
            words[j & 3u] ^= (1u << 25) | (j >> 2);
            marked &= marked - 1;
        }
    }
}
