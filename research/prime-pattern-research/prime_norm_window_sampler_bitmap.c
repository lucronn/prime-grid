/* Positive hit stream for a 32,767-position panel. Bit zero is unused. */
#include <stddef.h>
#include <stdint.h>
#include <string.h>

int panel_xor(const uint16_t *addresses, size_t length, uint64_t *seen) {
    memset(seen, 0, 512 * sizeof(*seen));
    /* XOR of the one-based addresses of the initially empty panel is zero. */
    unsigned result = 0;
    for (size_t i = 0; i < length; ++i) {
        unsigned slot = addresses[i];
        if (!slot || slot >= 32768) return -1;
        uint64_t mask = UINT64_C(1) << (slot & 63);
        uint64_t *word = &seen[slot >> 6];
        if (!(*word & mask)) result ^= slot;
        *word |= mask;
    }
    return (int)result;
}
