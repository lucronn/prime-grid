// Direct subset sums for every normalized step, then lift one decimal place.
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <vector>

#ifdef NDEBUG
#error Keep the arithmetic checks enabled.
#endif

namespace {
constexpr int size = 1 << 13, center = 1 << 6;
constexpr char fail = '0', middle = '1', all = '2';
using Profile = std::array<int, 4>;
using States = std::vector<char>;

struct Subsets {
    std::array<Profile, size> moments{};
    std::vector<int> masks;
    std::array<int, size> ending{}, previous{};

    Subsets() {
        std::set<Profile> distinct;
        for (int mask = 0; mask < size; ++mask) {
            if (mask) {
                const int low = mask & -mask, i = __builtin_ctz(low)-6;
                moments[mask] = moments[mask-low];
                int power = 1;
                for (int& entry : moments[mask]) {
                    entry += power;
                    power *= i;
                }
            }
            if (distinct.insert(moments[mask]).second) masks.push_back(mask);
        }
        assert(masks.size() == 8128);
        // Confirm on these row coordinates that duplicate profiles
        // have the same center bit, even before modular reduction.
        std::set<Profile> off;
        for (int m = 0; m < size; ++m)
            if (!(m & center)) off.insert(moments[m]);
        for (int m = center; m < size; ++m)
            if (m & center) assert(!off.count(moments[m]));
    }

    void fill(int t, int modulus) {
        for (int i = -6; i <= 6; ++i) {
            const long long p = (1LL + 10LL*t*i + modulus) % modulus;
            ending[1 << (i+6)] = int((p*p % modulus)*p % modulus);
        }
        for (int mask = 1; mask < size; ++mask) {
            const int low = mask & -mask;
            ending[mask] = ending[mask-low] + ending[low];
        }
    }

    std::pair<States, States> count(int modulus) {
        const int period = modulus/10;
        States base(period, all), lifted(modulus, all);
        std::vector<int> head(modulus, -1);
        for (int t = 0; t <= period/2; ++t) {
            fill(t, 10*modulus);
            char state = all;
            std::array<char, 10> digit;
            digit.fill(all);
            int ambiguous = 0;
            for (int m : masks) {
                int& first = head[ending[m] % modulus];
                for (int j = first; j != -1; j = previous[j]) {
                    const bool changes = (m ^ j) & center;
                    const char outcome = changes ? fail : middle;
                    state = std::min(state, outcome);
                    // t -> t + h * period adds h * modulus to the
                    // normalized step. The derivative mod 10 is 3*i.
                    const int delta = (ending[m]-ending[j])/modulus;
                    const int slope = 3*(moments[m][1]-moments[j][1]);
                    for (int h = 0; h < 10; ++h) {
                        if ((delta + slope*h) % 10) continue;
                        if (changes && digit[h] != fail) ++ambiguous;
                        digit[h] = std::min(digit[h], outcome);
                    }
                    if (ambiguous == 10) break;
                }
                previous[m] = first;
                first = m;
                if (ambiguous == 10) break;
            }
            for (int m : masks) head[ending[m] % modulus] = -1;
            // Negating the step reverses all thirteen rows.
            base[t] = base[(period-t)%period] = state;
            for (int h = 0; h < 10; ++h) {
                const int v = t + h*period, opposite = (modulus-v)%modulus;
                if (t == 0 || t == period/2) assert(digit[h] == digit[opposite/period]);
                lifted[v] = lifted[opposite] = digit[h];
            }
        }
        return {base, lifted};
    }
};

void save(const std::string& dir, int k, const States& states) {
    std::array<int, 3> counts{}, unit{};
    for (int t = 0; t < int(states.size()); ++t) {
        ++counts.at(states[t]-fail);
        if (std::gcd(t,10) == 1) ++unit.at(states[t]-fail);
    }
    std::cout << k << " digits: fail, middle only, all " << counts[0] << ' '
              << counts[1] << ' ' << counts[2] << " units " << unit[0] << ' '
              << unit[1] << ' ' << unit[2] << '\n';
    std::ofstream out(dir + "/digits" + std::to_string(k) + ".txt");
    out.write(states.data(), states.size());
    out.close();
    assert(out.good());
}
} // namespace

int main(int argc, char** argv) {
    assert(argc == 2);
    Subsets subsets;
    auto [five, six] = subsets.count(100000);
    auto [repeat, seven] = subsets.count(1000000);
    assert(six == repeat);
    save(argv[1], 5, five);
    save(argv[1], 6, six);
    save(argv[1], 7, seven);
}
