// Replay the checked streams using a sparse table of exact neighborhoods.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <vector>

#ifdef NDEBUG
#error "Enable assertions to verify the streams"
#endif

using Score = std::array<int, 4>; // column, marked sides, double step, blank sites
constexpr int center = 15113803;
constexpr int reports[] = {756839,   859433,   1257787,  1398269,  2976221,  3021377,  6972593,
                           13466917, 20996011, 24036583, 25964951, 30402457, 32582657, 37156667,
                           42643801, 43112609, 57885161, 74207281, 77232917, 82589933};

bool prime(int n) {
    for (int d = 2; d*d <= n; ++d)
        if (n % d == 0) return false;
    return n >= 2;
}

Score measure(int p) {
    assert(prime(p));
    Score counts{};
    for (int row = -6; row <= 6; ++row) {
        int offset = 30030 * row;
        if (row) counts[2] += prime(p + 2*offset);
        for (int col = -6; col <= 6; ++col) {
            if (!row && !col) continue;
            int index = !col ? 0 : (prime(center + offset + col) ? 1 : 3);
            counts[index] += prime(p + offset + col);
        }
    }
    return counts;
}

void show(int p, const Score &s) {
    printf("%d (%d,%d,%d,%d)", p, s[0], s[1], s[2], s[3]);
}

bool divides(int p, uint64_t q) {
    using Wide = unsigned __int128;
    uint64_t base = 2, result = 1;
    while (p) {
        if (p & 1) result = Wide(result) * base % q;
        base = Wide(base) * base % q;
        p /= 2;
    }
    return result == 1;
}

struct Counts {
    int at_least = 0, ties = 0, strict_all = 0;

    bool add(const Score &s, const Score &target, int dimensions, int frequency) {
        int higher = 0;
        for (int j = 0; j < dimensions; ++j) {
            if (s[j] < target[j]) return false;
            higher += s[j] > target[j];
        }
        at_least += frequency;
        if (!higher) ties += frequency;
        if (higher == dimensions) strict_all += frequency;
        return true;
    }
};

long double chance(int size, int successes, int picks) {
    long double miss = 1;
    for (int draw = 0; draw < picks; ++draw)
        miss *= 1 - static_cast<long double>(successes) / (size - draw);
    return 1 - miss;
}

int main(int argc, char **argv) {
    assert(argc == 2);
    const std::filesystem::path root(argv[1]);
    constexpr int historical = 4847601, prize = 5914770, total = historical + prize;
    auto open = [&](const char *name, uintmax_t bytes) {
        assert(std::filesystem::file_size(root/name) == bytes);
        return std::ifstream(root/name, std::ios::binary);
    };
    auto rows = open("records.bin", 7*total);
    auto pixels = open("pixels.bin", 2*total);
    auto more = open("more.bin", prize);
    std::map<Score, int> frequencies;
    std::map<int, Score> discoveries;
    auto group = [](int p) { return 4 * (p / 1000000) + p % 4; };
    std::map<int, std::map<Score, int>> strata;
    for (int p : reports) strata[group(p)];
    assert(strata.size() == std::size(reports));
    struct Panel { int n = 0, screened = 0, passed = 0, chosen = 0; };
    std::map<int, Panel> panels;
    int slots = 0, passed = 0;
    const Score record = measure(136279841);
    show(136279841, record);
    puts("");
    int previous = 0, kept = 0, hits = 0, examples = 0;
    Counts composites;
    for (int i = 0; i < total; ++i) {
        unsigned char r[7], a[2];
        rows.read(reinterpret_cast<char *>(r), 7);
        pixels.read(reinterpret_cast<char *>(a), 2);
        assert(rows && pixels && r[3] < 128);
        int p = r[0] + 256*r[1] + 65536*r[2] + 16777216*r[3];
        assert(p > previous && r[6] <= 32);
        previous = p;
        Score s{r[4], a[0]-r[4], r[5], a[1]-a[0]};
        assert(s[0] <= 12 && s[1] >= 0 && s[1] <= 22 && s[2] <= 12 && s[3] >= 0 && s[3] <= 134);
        if (i < historical) {
            assert(p >= 500000 && p < 84000000);
            if (r[6] || p == center) continue;
            ++kept;
            ++frequencies[s];
            auto stratum = strata.find(group(p));
            if (stratum != strata.end()) ++stratum->second[s];
            if (std::binary_search(std::begin(reports), std::end(reports), p)) {
                assert(s == measure(p));
                discoveries.emplace(p, s);
            }
            continue;
        }
        assert(p >= 333000000 && p < 450000000);
        int k = more.get();
        assert(k >= 0 && k <= 128 && (k <= 32 ? k : 0) == r[6]);
        if (k == 0 || k > 32) {
            auto &panel = panels[group(p)];
            ++panel.n;
            panel.screened += k == 0 || k > 64;
            panel.passed += k == 0;
            if (r[4] >= 5 && a[0] >= r[4]+9 && r[5] >= 6 && a[1] >= a[0]+11) {
                assert(s == measure(p));
                show(p, s);
                printf(" nominee k=%d\n", k);
                ++slots;
                ++panel.chosen;
                passed += k == 0;
            }
        }
        if (p == 356185933 || p == 391596763 || p == 403573063) {
            assert(s == measure(p) && a[0] == 20);
            show(p, s);
            puts("");
            ++examples;
        }
        if (k <= 32) continue;
        ++hits;
        Counts before = composites;
        if (!composites.add(s, record, 4, 1)) continue;
        if ((before.at_least == before.ties && s != record) || (!before.ties && s == record) ||
            (!before.strict_all && composites.strict_all)) {
            uint64_t q = 2ULL*k*p + 1;
            assert(s == measure(p) && divides(p, q) && !divides(p, q+2));
            show(p, s);
            printf(" k=%d q=%llu\n", k, static_cast<unsigned long long>(q));
        }
    }
    assert(kept == 4103240 && discoveries.size() == 20 && examples == 3 && hits == 277374);
    printf("Composite hits %d at least %d tied %d strict all %d\n", hits,
           composites.at_least, composites.ties, composites.strict_all);
    long double uniform = 0, direct = 0;
    for (const auto &item : panels) {
        const auto &v = item.second;
        assert(v.screened > 0 && v.chosen <= v.screened);
        uniform += 1.0L * v.chosen * v.passed / v.n;
        direct += 1.0L * v.chosen * v.passed / v.screened;
    }
    printf("Prize slots %d passed %d uniform %.14Lg direct %.14Lg\n", slots, passed, uniform, direct);
    std::map<Score, bool> rare;
    for (const auto &item : frequencies) {
        Counts c;
        for (const auto &[s, n] : frequencies) {
            c.add(s, item.first, 4, n);
            if (c.at_least > 377) break;
        }
        rare[item.first] = c.at_least <= 377;
    }
    long double miss = 1;
    for (const auto &stratum : strata) {
        int number = 0, small = 0;
        for (const auto &[s, n] : stratum.second) {
            number += n;
            if (rare.at(s)) small += n;
        }
        assert(number > 0);
        miss *= 1 - static_cast<long double>(small) / number;
    }
    printf("Historical tail %.14Lg\n", 1 - miss);
    for (int d = 1; d <= 4; ++d) {
        int best = kept, min_all = kept, min_total = kept;
        std::vector<int> sizes;
        std::vector<int> wins;
        for (const auto &[p, target] : discoveries) {
            Counts c;
            for (const auto &[s, n] : frequencies) c.add(s, target, d, n);
            assert(c.ties > 0);
            int ahead = c.at_least - c.ties;
            show(p, target);
            printf(" d=%d ahead=%d tied=%d strict_all=%d\n", d, ahead, c.ties, c.strict_all);
            best = std::min(best, ahead+1);
            min_all = std::min(min_all, c.strict_all);
            min_total = std::min(min_total, c.at_least);
            Counts included;
            for (const auto &report : discoveries) included.add(report.second, target, d, 1);
            sizes.push_back(c.at_least);
            wins.push_back(included.at_least);
        }
        printf("d=%d best rank=%d min strict all=%d min including ties=%d\n",
               d, best, min_all, min_total);
        auto sorted = sizes;
        std::sort(sorted.begin(), sorted.end());
        for (int budget : {1, 14}) {
            assert(budget <= min_total);
            long double upper = 0, attained = 0;
            for (size_t i = 0; i < sizes.size(); ++i) {
                upper = std::max(upper, chance(sorted[i], i+1, budget));
                attained = std::max(attained, chance(sizes[i], wins[i], budget));
            }
            assert(upper == attained);
            printf("Sharp probability %d %.14Lg\n", budget, upper);
        }
    }
}
