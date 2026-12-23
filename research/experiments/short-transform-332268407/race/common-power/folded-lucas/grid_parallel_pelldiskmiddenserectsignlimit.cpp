// Upper bound on all local strike weights through 2^48. The grid is not scanned.
#include <array>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <sys/resource.h>
#include <vector>

using Word = uint64_t;
constexpr int stride = 1679616;
constexpr int low = ((Word{1} << 40) - 1) / stride;
constexpr int high = ((Word{1} << 48) - 1) / stride;
constexpr int bound = 1 << 24;
constexpr Word scale = Word{1} << 52;

int inverse(int r) {
    Word x = stride % r, y = 1;
    for (int j = r - 2; j; j >>= 1) {
        if (j % 2) y = y * x % r;
        x = x * x % r;
    }
    return int(y);
}

std::vector<bool> sieve() {
    std::vector<bool> composite(bound + 1), blocked(high + 1);
    for (int r = 2; r <= bound; ++r) {
        if (composite[r]) continue;
        if (r <= bound / r)
            for (int j = r * r; j <= bound; j += r) composite[j] = true;
        if (r < 5) continue;
        // If the progression meets r itself, that index lies below low.
        for (int k = r - inverse(r); k <= high; k += r) blocked[k] = true;
    }
    return blocked;
}

template<int Prime>
std::array<bool,Prime> squares() {
    std::array<bool,Prime> table{};
    for (Word i = 1; i <= Prime / 2; ++i) table[i * i % Prime] = true;
    return table;
}

int main() {
    rlimit budget{12,13};
    if (setrlimit(RLIMIT_CPU, &budget) || setpriority(PRIO_PROCESS,0,19)) return 1;
    auto blocked = sieve();
    auto first = squares<61487>();
    auto second = squares<21523>();
    int eligible = 0, singles = 0, doubles = 0;
    Word upper = 0;
    int k = low + 1;
    for (int bits = 41; bits <= 48; ++bits) {
        int last = ((Word{1} << bits) - 1) / stride;
        for (; k <= last; ++k) {
            if (blocked[k]) continue;
            ++eligible;
            Word p = Word(stride) * k + 1;
            bool square = first[p % 61487] == second[p % 21523];
            if (square != (k % 2 == 0)) continue;
            int h = k % 3 == 0 ? 2 : 1;
            if (h == 1) ++singles;
            else ++doubles;
            // -log(1-h/k) <= h/(k-h), rounded up to a multiple of 2^-52.
            upper += (h * scale + k - h - 1) / (k - h);
        }
        std::cout << bits << ' ' << eligible << ' ' << singles << ' ' << doubles
                  << ' ' << upper << '\n';
    }
    std::cerr << "CPU " << double(std::clock()) / CLOCKS_PER_SEC << '\n';
    return std::cout ? 0 : 1;
}
