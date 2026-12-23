// rectcore.hpp supplies the previous screen's arithmetic and packed row format.
#include "rectcore.hpp"

struct CatalogMatcher {
    std::array<uint16_t, Buckets> head;
    std::array<uint16_t, Side> next;
    std::array<Word, Side> key;

    // Keep every incidence, including overlaps, to optimize the divisor budget.
    void record(Word p, const Mask& base, Mask& rows, std::ostream& out, bool transpose) {
        Word m = (p - 1) / 6;
        assert(p % 36 == 7 || p % 36 == 31);
        assert(std::gcd(m, 6u) == 1);
        assert(power(16, m, p) == 1 && power(81, m, p) == 1);
        Word x = transpose ? power(3, B, p) : power(2, A, p);
        Word inverse = transpose ? (p + 1) / 2 : (2 * p + 1) / 3;
        Word y = p - power(inverse, transpose ? A : B, p);
        Ratio advance_x(transpose ? 81 : 16, p);
        Ratio advance_y(power(inverse, 4, p), p);

        head.fill(End);
        for (Word i = 0; i < Side; ++i) {
            Word bucket = x & (Buckets - 1);
            next[i] = head[bucket];
            head[bucket] = i;
            key[i] = x;
            x = advance_x(x);
        }
        for (Word j = 0; j < Side; ++j) {
            for (Word i = head[y & (Buckets - 1)]; i != End; i = next[i]) {
                if (key[i] != y) continue;
                Word col = transpose ? j : i;
                Word row = transpose ? i : j;
                if (!live(base, col, row)) continue;
                Wide u = power(2, A + 4 * col, p);
                Wide v = power(3, B + 4 * row, p);
                assert((u * v + 1) % p == 0);
                Word address = row * Side + col;
                out << p << ' ' << address << '\n';
                rows[address >> 3] &= ~(1u << (address & 7));
            }
            y = advance_y(y);
        }
    }
};

int main(int argc, char** argv) {
    struct rlimit budget{10, 10};
    assert(setrlimit(RLIMIT_CPU, &budget) == 0);
    assert(argc == 2);
    bool transpose = std::string(argv[1]) == "transpose";
    Mask source(Side * Side / 8);
    std::ifstream file("base.bits", std::ios::binary);
    file.read(reinterpret_cast<char*>(source.data()), source.size());
    assert(file.good());
    std::ifstream input("divisors.txt");
    std::ofstream report("incidences.txt");
    Mask rows = source;
    CatalogMatcher matcher;
    Word p;
    while (input >> p) matcher.record(p, source, rows, report, transpose);
    assert(input.eof() && report.good());
    save("new.bits", rows);
    std::cout << "Native CPU s " << seconds() << std::endl;
}
