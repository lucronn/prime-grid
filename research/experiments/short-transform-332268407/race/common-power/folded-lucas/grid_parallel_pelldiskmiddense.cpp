// Reduced dense-grid controls. The bit sizes here fit into unsigned machine words.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <vector>

using Word = std::uint64_t;

static Word integer_root(Word n) {
    Word s = static_cast<Word>(std::sqrt(static_cast<double>(n)));
    while ((s + 1) * (s + 1) <= n) ++s;
    while (s * s > n) --s;
    return s;
}

// For an odd A = 1 mod 8, get one root mod 2^q. Its negative is the other
// root class modulo 2^q when the equation is imposed modulo 2^(q+1).
static Word root(Word a, unsigned q) {
    const Word Q = Word(1) << q;
    Word inv = 1;
    for (unsigned bits = 2; bits < q; bits = 2 * bits - 1) {
        inv *= (3 - a * inv * inv) >> 1;
    }
    const Word x = (a * inv) & (Q - 1);
    assert(((x * x - a) & (2 * Q - 1)) == 0);
    return x;
}

static void sweep(unsigned q, Word count) {
    assert(q >= 4 && q <= 48 && q % 4 == 0 && count && count <= (1u << 27));
    const Word Q = Word(1) << q;
    const Word step = 30 * Q;
    assert(count <= (Word(1) << 62) / step);
    const Word upper = Q + 1 + step * (count - 1);
    const Word max_y = integer_root((upper - 5) / 12);
    const Word inverse_five = 0xcccccccccccccccdULL;
    std::vector<unsigned char> mask((count + 7) / 8);
    const std::clock_t start = std::clock();
    Word roots = 0, hits = 0;
    // Exactly one sign of each positive y satisfies y = 1 mod 10.
    for (std::int64_t y = 1 - 10 * std::int64_t((max_y + 1) / 10);
         y <= std::int64_t(max_y); y += 10) {
        const Word vertical = 12 * Word(y * y);
        const Word max_x = integer_root((upper - vertical) / 5);
        const Word first = root(inverse_five * (Q + 1 - vertical), q);
        ++roots;
        for (Word x : {first, Q - first}) {
            // x > 0, odd, with x not divisible by three.
            for (; x <= max_x; x += Q) {
                if (x % 3 == 0) continue;
                const Word n = 5 * x * x + vertical;
                const Word j = ((n - 1) >> q) / 30;
                assert(n == Q + 1 + j * step && j < count);
                mask[j / 8] ^= 1u << (j % 8);
                ++hits;
            }
        }
    }
    std::fprintf(stderr, "q=%u count=%llu roots=%llu pairs=%llu CPU=%.6f\n", q,
                 (unsigned long long)count, (unsigned long long)roots,
                 (unsigned long long)hits, double(std::clock() - start) / CLOCKS_PER_SEC);
    if (std::fwrite(mask.data(), 1, mask.size(), stdout) != mask.size()) std::abort();
}

static void lookup(int count, char** args) {
    // Match the decoded tags by one forward scan of the public labels.
    constexpr unsigned H = 1u << 27;
    constexpr unsigned modulus = H + 0x16ad;
    std::vector<unsigned> tags;
    for (int i = 0; i < count; ++i) {
        const unsigned tag = std::strtoul(args[i], nullptr, 10);
        assert(tag > 0 && tag < H);
        tags.push_back(tag);
    }
    std::sort(tags.begin(), tags.end());
    assert(std::adjacent_find(tags.begin(), tags.end()) == tags.end());
    const std::clock_t start = std::clock();
    unsigned tag = 1;
    std::vector<unsigned char> possible(1u << 16);
    for (unsigned t : tags) possible[t & 65535] = 1;
    for (unsigned j = 1; j < H; ++j) {
        tag <<= 1;
        if (tag & H) tag ^= modulus;
        if (possible[tag & 65535] && std::binary_search(tags.begin(), tags.end(), tag))
            std::printf("%u %u\n", tag, j);
    }
    assert(tag == 1);
    std::fprintf(stderr, "Complete label scan CPU=%.6f\n",
                 double(std::clock() - start) / CLOCKS_PER_SEC);
}

int main(int argc, char** argv) {
    assert(argc >= 3);
    if (argv[1][0] == 't') {
        lookup(argc - 2, argv + 2);
    } else {
        assert(argc == 3);
        sweep(std::strtoul(argv[1], nullptr, 10), std::strtoull(argv[2], nullptr, 10));
    }
}
