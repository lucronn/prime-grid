// Independent row-by-row replay of the signed Aurifeuillean grid.
#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace {
constexpr int width = 512;
constexpr int slots = 1 << 14;

struct Entry {
    uint32_t target;
    int16_t next;
    uint16_t column;
    uint8_t keep;
};

uint32_t slot(uint32_t residue) {
    return (residue * 0x9e3779b9u) >> 18;
}

uint32_t replay_prime(uint8_t* mask, size_t rows, const uint8_t* steps,
                      const uint32_t* data) {
    const uint32_t q = data[0];
    const uint32_t inverse = data[2];
    const uint32_t* ratios = data + 3;
    int16_t heads[slots];
    std::fill_n(heads, slots, -1);
    Entry entries[8 * width];
    int16_t used = 0;
    auto insert = [&](uint32_t value, uint16_t column, uint8_t keep) {
        int16_t& head = heads[slot(value)];
        entries[used] = {value, head, column, keep};
        head = used++;
    };

    // Each root specifies the first-column residues that would hit it
    // at the successive columns. Keep duplicates even for short periods.
    for (int i = 0; i < 4; ++i) {
        uint32_t target = data[5 + i];
        for (uint16_t col = 0; col < width; ++col) {
            insert(target, col, 2);
            insert(q - target, col, 1);
            target = uint64_t(target) * inverse % q;
        }
    }

    uint32_t hits = 0;
    uint32_t first = data[1];
    for (size_t row = 0; row < rows; ++row) {
        for (int index = heads[slot(first)]; index != -1; index = entries[index].next) {
            const Entry& entry = entries[index];
            if (entry.target == first) {
                mask[row * width + entry.column] &= entry.keep;
                ++hits;
            }
        }
        if (row + 1 < rows)
            first = uint64_t(first) * ratios[steps[row]] % q;
    }
    return hits;
}
}  // namespace

extern "C" void replay(uint8_t* mask, size_t rows, const uint8_t* steps,
                       const uint32_t* parameters, size_t count, uint32_t* hits) {
    for (size_t i = 0; i < count; ++i)
        hits[i] = replay_prime(mask, rows, steps, parameters + 9 * i);
}
