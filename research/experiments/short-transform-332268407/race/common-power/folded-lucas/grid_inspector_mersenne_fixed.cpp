// Test both heights k=2l and k=2l-1 against one shared 2-adic root.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <vector>

namespace {
constexpr unsigned limit = 251;
using Row = std::array<uint8_t, limit>;
std::array<Row, limit> allowed;
std::array<unsigned, limit> powers;

bool prime(unsigned q) {
    for (unsigned d = 2; d*d <= q; ++d)
        if (q % d == 0) return false;
    return true;
}

void make_table(unsigned q) {
    Row square{};
    for (unsigned z = 0; z < q; ++z) square[2*z*z % q] = 1;
    // The phase is l mod (q-1). The six signed values are u=prefix+n*4^l.
    constexpr int shifts[] = {-2, -1, 0, 1, -1, 0};
    unsigned scale = 1;
    for (unsigned phase = 0; phase < q-1; ++phase) {
        powers[phase] = scale;
        unsigned power = scale*scale % q;
        for (unsigned r = 0; r < q; ++r) {
            unsigned mask = 0;
            for (int i = 0; i < 6; ++i) {
                unsigned u = (int(r + 2*q) + shifts[i]*int(scale)) % int(q);
                unsigned factor = i < 4 ? 2 : (q+1)/2;
                unsigned m = (factor*power + q-1) % q;
                if (square[(5*m + 3*(q - u*u % q)) % q]) mask |= 1u << i;
            }
            allowed[phase][r] = mask;
        }
        scale = scale*4 % q;
    }
    assert(scale == 1);
}
}

int main() {
    unsigned low, high;
    if (std::scanf("%u %u", &low, &high) != 2 || std::getchar() != '\n') return 1;
    if (low < 2 || low > high || high > 130000000) return 1;
    const auto start = std::clock();
    // Each little-endian word contains sixteen base-four digits.
    uint32_t endian = 1;
    assert(*reinterpret_cast<uint8_t*>(&endian) == 1);
    std::vector<uint32_t> words(high/16+1);
    if (std::fread(words.data(), sizeof(uint32_t), words.size(), stdin) != words.size())
        return 1;
    std::vector<uint16_t> live(words.size());
    std::vector<uint8_t> masks(high-low+1, 63);
    for (unsigned l = low; l <= high; ++l) live[l/16] |= 1u << (l%16);

    unsigned remaining = high-low+1;
    for (unsigned q = 7; q <= limit && remaining; q += 2) {
        if (!prime(q)) continue;
        make_table(q);
        remaining = 0;
        unsigned prefix = 0;
        unsigned phase = 0;
        const unsigned step = 16 % (q-1);
        for (unsigned block = 0; block < words.size(); ++block) {
            const uint64_t scale = powers[phase];
            const uint32_t digits = words[block];
            unsigned active = live[block];
            unsigned keep = 0;
            while (active) {
                const unsigned bit = __builtin_ctz(active);
                active &= active-1;
                const uint32_t tail = digits & ((1u << (2*bit))-1);
                const unsigned r = (prefix + scale*tail) % q;
                auto& mask = masks[16*block + bit - low];
                mask &= allowed[(phase+bit) % (q-1)][r];
                if (mask) keep |= 1u << bit;
            }
            live[block] = keep;
            remaining += __builtin_popcount(keep);
            prefix = (prefix + scale*digits) % q;
            phase += step;
            if (phase >= q-1) phase -= q-1;
        }
        std::fprintf(stderr, "q=%u paired heights left=%u\n", q, remaining);
    }
    std::fprintf(stderr, "C++ CPU seconds %.4f\n", double(std::clock()-start)/CLOCKS_PER_SEC);
    for (unsigned l = low; l <= high; ++l)
        if (masks[l-low]) std::printf("%u %u\n", l, unsigned(masks[l-low]));
}
