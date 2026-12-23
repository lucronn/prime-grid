// Screen a small fixed patch with segmented prime tables.
#include "rectcore.hpp"

constexpr Word Low = 1u << 27, High = 1u << 30;
constexpr Word Width = 70, Height = 54;
constexpr Word Span = 6 * (1u << 18);

struct Patch {
    std::array<Word, Width * Height> witness{};
    std::array<uint8_t, Width> next;
    std::array<Word, Width> key;
    Word removed = 0;
    Word examined = 0;

    // The second pass exchanges the axes and inverts the matched powers.
    template<bool Columns>
    void test(Word p) {
        ++examined;
        Word width = Columns ? Width : Height;
        Word height = Columns ? Height : Width;
        Word x = power(Columns ? 2 : p - 3, Columns ? A : B, p);
        Word inverse = Columns ? (p - 1) / 3 : (p + 1) / 2;
        Word y = power(inverse, Columns ? B : A, p);
        Ratio next_x(Columns ? 16 : 81, p);
        Ratio next_y(power(inverse, 4, p), p);
        uint8_t head[256]{};
        for (Word i = 0; i < width; ++i) {
            key[i] = x;
            next[i] = head[x & 255];
            head[x & 255] = i + 1;
            x = next_x(x);
        }
        for (Word j = 0; j < height; ++j) {
            for (Word link = head[y & 255]; link; link = next[link - 1]) {
                if (key[link - 1] != y) continue;
                Word col = Columns ? link - 1 : j;
                Word row = Columns ? j : link - 1;
                Word& hit = witness[row * Width + col];
                if (hit != 0) continue;
                Wide u = power(2, A + 4 * col, p);
                Wide v = power(3, B + 4 * row, p);
                assert((u * v + 1) % p == 0);
                hit = p;
                ++removed;
            }
            y = next_y(y);
        }
    }
};

std::vector<Word> small_primes() {
    std::vector<Word> primes;
    std::vector<bool> composite(32769);
    for (Word q = 2; q <= 32768; ++q) {
        if (composite[q]) continue;
        for (Word t = q*q; t <= 32768; t += q) composite[t] = true;
        if (q >= 5) primes.push_back(q);
    }
    return primes;
}

int main(int argc, char** argv) {
    struct rlimit budget{22, 23};
    assert(setrlimit(RLIMIT_CPU, &budget) == 0 && argc == 2);
    const std::string mode = argv[1];
    assert(mode == "columns" || mode == "rows");
    Mask rows(Side * Side / 8);
    std::ifstream input("input.bits", std::ios::binary);
    input.read(reinterpret_cast<char*>(rows.data()), rows.size());
    assert(input.good());

    Patch patch;
    Word start = 0;
    for (Word j = 0; j < Height; ++j) {
        for (Word i = 0; i < Width; ++i) {
            if (live(rows, i, j)) ++start;
            else patch.witness[j * Width + i] = 1;
        }
    }
    assert(start == 307);
    auto primes = small_primes();
    std::vector<uint8_t> composite(Span / 6);
    for (Word base = Low; base < High; base += Span) {
        // Enumerate only p = 1 mod 6. All prime factors meet this condition.
        Word first_p = base + (7 - base % 6) % 6;
        Word end = std::min(High, base + Span);
        Word size = (end - first_p + 5) / 6;
        std::fill(composite.begin(), composite.end(), 0);
        for (Word q : primes) {
            if (q * q >= end) break;
            Word strike = std::max(q * q, ((first_p + q - 1) / q) * q);
            while (strike % 6 != 1) strike += q;
            for (Word i = (strike - first_p) / 6; i < size; i += q)
                composite[i] = 1;
        }
        for (Word i = 0; i < size; ++i) {
            if (composite[i]) continue;
            Word p = first_p + 6 * i;
            if (mode == "columns") patch.test<true>(p);
            else patch.test<false>(p);
        }
    }
    std::ofstream out(mode + ".txt");
    for (Word j = 0; j < Height; ++j) {
        for (Word i = 0; i < Width; ++i) {
            Word p = patch.witness[j * Width + i];
            if (p > 1) out << i << ' ' << j << ' ' << p << '\n';
        }
    }
    assert(out.good());
    std::cout << mode << " primes, removed, CPU seconds "
              << patch.examined << ' ' << patch.removed << ' ' << seconds() << std::endl;
}
