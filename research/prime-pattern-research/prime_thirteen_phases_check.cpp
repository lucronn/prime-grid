// Direct prime bitmap replay for the first 13 centers in each other maximal run.
// Output columns: start, step, distance, zero-based rotation of LLLRRR.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

#ifdef NDEBUG
#error This replay requires assertions.
#endif

namespace {
constexpr int top = 536838145;
constexpr int original = 14933623;
constexpr int wheel = 30030;
constexpr int rows = 13;
constexpr int phases = 6;
constexpr unsigned all = (1u << phases) - 1;

class OddPrimes {
    std::vector<std::uint64_t> composite;

    void strike(int n) {
        composite[n / 128] |= std::uint64_t{1} << ((n / 2) % 64);
    }

public:
    OddPrimes() : composite(top / 128 + 1) {
        strike(1);
        for (int p = 3; p*p <= top; p += 2) {
            if (!prime(p)) continue;
            for (int n = p*p; n <= top; n += 2*p) strike(n);
        }
    }

    // All centers are odd and the wheel admits only even distances.
    bool prime(int n) const {
        return ((composite[n / 128] >> ((n / 2) % 64)) & 1) == 0;
    }
};

constexpr auto left_masks() {
    std::array<unsigned, rows> left{};
    for (int i = 0; i < rows; ++i)
        for (int phase = 0; phase < phases; ++phase)
            if ((i + phase) % phases < 3) left[i] |= 1u << phase;
    return left;
}

void scan(int start, int step, const OddPrimes& primes, bool extend = false) {
    constexpr auto left = left_masks();
    const int last = start + (rows-1)*step;
    const int limit = std::min({extend ? top : original-1, start-1, top-last});
    const int first = extend ? 1 : wheel/2;
    if (limit < first) return;

    // A common divisor with the wheel strikes an entire side. Each phase
    // needs at least six distinct primes there, so equality cannot rescue it.
    std::vector<int> offsets;
    for (int r = 0; r < wheel; r += 2) {
        if (std::gcd(start-r, wheel) == 1 && std::gcd(start+r, wheel) == 1)
            offsets.push_back(r);
    }
    assert(offsets.size() == 1485);
    for (int base = 0; base <= limit; base += wheel) {
        for (int offset : offsets) {
            const int d = base + offset;
            if (d < first) continue;
            if (d > limit) break;
            unsigned alive = all;
            for (int i = 0; i < rows && alive; ++i) {
                const int center = start + i*step;
                if (!primes.prime(center-d)) alive &= all ^ left[i];
                if (!primes.prime(center+d)) alive &= left[i];
            }
            if (!alive) continue;
            // Reject coincidences with a center or between the two sides.
            if (d <= 12*step && d % step == 0) continue;
            if (2*d <= 12*step && (2*d) % step == 0) continue;
            for (int phase = 0; phase < phases; ++phase) {
                if (alive & (1u << phase))
                    std::cout << start << ' ' << step << ' ' << d << ' ' << phase << '\n';
            }
        }
    }
}
}  // namespace

int main(int argc, char** argv) {
    const OddPrimes primes;
    if (argc == 2 && std::string(argv[1]) == "--extend") {
        scan(276728119, 510510, primes, true);
        return 0;
    }
    assert(argc == 1);
    std::ifstream input("prime_thirteen.csv");
    std::string line;
    assert(std::getline(input, line) && line.find("length,first,step,last") == 0);
    int scanned = 0, skipped = 0;
    while (std::getline(input, line)) {
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream fields(line);
        int length, start, step, last;
        assert(fields >> length >> start >> step >> last);
        assert(length >= rows && start > 2 && start % 2 == 1);
        assert(step > 0 && step % wheel == 0);
        assert(last == start + (length-1)*step && last <= top);
        for (int i = 0; i < rows; ++i) assert(primes.prime(start+i*step));
        if (start == original && step == wheel) {
            ++skipped;
            continue;
        }
        scan(start, step, primes);
        ++scanned;
    }
    assert(input.eof() && scanned == 493 && skipped == 1);
}
