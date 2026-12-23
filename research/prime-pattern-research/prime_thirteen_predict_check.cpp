// Independent check of the historical GFN score and both screening depths.
// Input rows: n B score passes27. Optional second path: PrimeGrid history.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>

#ifdef NDEBUG
#error "Run the historical check with assertions enabled"
#endif

namespace {
constexpr int stride = 30030;
constexpr int primes[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31};
constexpr unsigned shallow = 1u << 24;
constexpr unsigned deep = 1u << 27;

unsigned residue(unsigned n, unsigned base, unsigned p) {
    std::uint64_t value = base % p;
    for (unsigned i = 0; i < n; ++i) value = value * value % p;
    return (value + 1) % p;
}

struct Pattern {
    unsigned sites[32][32]{};

    Pattern() {
        std::array<int, 18> offsets{};
        for (int r = 0; r < 13; ++r) offsets[r] = r * stride;
        offsets[13] = -2;
        offsets[14] = 6 * stride + 4;
        offsets[15] = 7 * stride + 4;
        offsets[16] = 8 * stride + 4;
        offsets[17] = 8 * stride + 6;
        for (int p : primes) {
            for (unsigned i = 0; i < offsets.size(); ++i)
                sites[p][(offsets[i] + p) % p] |= 1u << i;
        }
    }

    int score(unsigned n, unsigned base) const {
        int values[32]{};
        for (int p : primes) {
            values[p] = residue(n, base, p);
            assert(values[p] != 0);
        }
        int best = 0;
        for (int row = 0; row < 13; ++row) {
            for (int sign : {1, -1}) {
                // Site z hits zero when z = row*stride - sign*F modulo p.
                unsigned removed = 1u << row;
                for (int p : primes) {
                    int z = (row * stride + p - sign * values[p]) % p;
                    removed |= sites[p][z];
                }
                int remaining = 18 - __builtin_popcount(removed);
                if (row == 6) assert(remaining < 17);
                best = std::max(best, remaining);
            }
        }
        return best;
    }
};

struct Panel {
    unsigned n, low, high;
    std::vector<unsigned> divisors;
    std::unordered_set<unsigned> sample;
    unsigned rows = 0, retained = 0, reports = 0, eligible = 0;

    Panel(unsigned level, unsigned first, unsigned limit) : n(level), low(first), high(limit) {
        // At any odd prime divisor, B has order 2^(n+1).
        const unsigned step = 2u << n;
        for (unsigned q = step + 1; q < deep; q += step) {
            unsigned d = 3;
            while (d * d <= q && q % d != 0) d += 2;
            if (d * d > q) divisors.push_back(q);
        }
        assert(divisors.size() == (n == 16 ? 120 : 60));
    }

    bool passes27(unsigned base) const {
        assert(low <= base && base < high && base % 2 == 0);
        for (unsigned q : divisors) {
            if (residue(n, base, q) == 0) {
                assert(q >= shallow);
                return false;
            }
        }
        return true;
    }
};

void verify_history(const char* path, std::array<Panel, 2>& panels) {
    std::ifstream file(path);
    assert(file);
    std::unordered_set<unsigned> powers{1};
    for (std::uint64_t a = 3; a * a < panels[0].high; a += 2) {
        for (auto x = a * a; x < panels[0].high; x *= a) powers.insert(x);
    }
    unsigned previous[2]{};
    std::string line;
    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream source(line);
        unsigned n, base;
        std::string annotation;
        assert(source >> n >> base >> annotation);
        assert(n == 16 || n == 17);
        auto& panel = panels[n - 16];
        assert(previous[n - 16] < base && panel.passes27(base));
        previous[n - 16] = base;
        ++panel.reports;
        if (base % 3 == 0 || powers.count(base >> __builtin_ctz(base))) continue;
        assert(panel.sample.count(base));
        ++panel.eligible;
    }
    assert(file.eof());
    assert(panels[0].reports == 2856 && panels[0].eligible == 1903);
    assert(panels[1].reports == 927 && panels[1].eligible == 630);
}
}  // namespace

int main(int argc, char** argv) {
    assert(argc <= 3);
    std::ifstream file;
    if (argc > 1) file.open(argv[1]);
    std::istream& input = argc > 1 ? file : std::cin;
    assert(input);
    std::array<Panel, 2> panels = {Panel(16, 1u << 28, 9u << 26), Panel(17, 1u << 26, 1u << 28)};
    const Pattern pattern;
    std::string line;
    while (std::getline(input, line)) {
        std::istringstream row(line);
        unsigned n, base;
        int score, keep;
        assert(row >> n >> base >> score >> keep);
        assert((row >> std::ws).eof());
        assert((n == 16 || n == 17) && base % 3 != 0);
        auto& panel = panels[n - 16];
        assert(panel.passes27(base) == keep);
        assert(pattern.score(n, base) == score);
        panel.sample.insert(base);
        ++panel.rows;
        panel.retained += keep;
    }
    assert(input.eof() && panels[0].rows + panels[1].rows > 0);
    if (argc == 3) verify_history(argv[2], panels);
    for (const auto& panel : panels) {
        std::cout << "n " << panel.n << " checked " << panel.rows
                  << " distinct " << panel.sample.size() << " retained27 " << panel.retained;
        if (argc == 3)
            std::cout << " reports " << panel.reports << " eligible " << panel.eligible;
        std::cout << '\n';
    }
}
