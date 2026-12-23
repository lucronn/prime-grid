// One label-weighted read. The byte at x contains all j = 8*x + v.
#include <cassert>
#include <cstdint>
#include <cstring>

extern "C" void weighted(const std::uint8_t* marks, unsigned bytes,
                         const std::uint32_t* offsets, const std::uint16_t* projection,
                         const std::uint8_t* cubic, std::uint32_t* result) {
    assert(bytes <= (1u << 24) && bytes % 8 == 0);
    auto project = [projection](unsigned x) {
        return projection[x & 255u] ^ projection[256 + ((x >> 8) & 255u)]
               ^ projection[512 + (x >> 16)];
    };
    unsigned shifts[8];
    for (unsigned v = 0; v < 8; ++v) shifts[v] = project(offsets[v]);

    for (unsigned start = 0; start < bytes; start += 8) {
        std::uint64_t active;
        std::memcpy(&active, marks + start, sizeof(active));
        const unsigned high = projection[256 + ((start >> 8) & 255u)]
                              ^ projection[512 + (start >> 16)];
        while (active) {
            const unsigned offset = __builtin_ctzll(active);
            const unsigned x = start + (offset >> 3);
            const unsigned v = offset & 7u;
            const unsigned state = high ^ projection[x & 255u];
            const unsigned group = v ^ cubic[state ^ shifts[v]];
            result[group] ^= (1u << 24) | (x ^ offsets[v]);
            active &= active - 1;
        }
    }
}
