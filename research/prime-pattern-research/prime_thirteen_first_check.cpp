// Independent check of first-hit ranks and matching composite patterns.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>

#ifdef NDEBUG
#error "Enable assertions when verifying the coverage streams"
#endif

constexpr int D = 30030;
constexpr int reports[] = {756839,   859433,   1257787,  1398269,  2976221,  3021377,  6972593,
                           13466917, 20996011, 24036583, 25964951, 30402457, 32582657, 37156667,
                           42643801, 43112609, 57885161, 74207281, 77232917, 82589933, 136279841};

bool prime(int n) {
    for (int d = 2; d * d <= n; ++d) {
        if (n % d == 0) {
            return false;
        }
    }
    return n >= 2;
}

template <typename Lookup> int key(int p, int spacing, Lookup test) {
    int bits = (p % 4) / 2;
    for (int j = 6; j >= -6; --j) {
        if (j) {
            bits = 2 * bits + test(p + j * spacing);
        }
    }
    return bits;
}

bool divides(int p, uint64_t q) {
    using Wide = unsigned __int128;
    uint64_t a = 2, b = 1;
    while (p) {
        if (p & 1) {
            b = Wide(b) * a % q;
        }
        p /= 2;
        a = Wide(a) * a % q;
    }
    return b == 1;
}

struct Group {
    int n = 0, wins = 0;

    void add(bool hit) {
        ++n;
        wins += hit;
    }

    long double miss(int t) const {
        if (t > n - wins) {
            return 0;
        }
        long double result = 1;
        for (int w = 0; w < wins; ++w) {
            result *= 1 - (long double)t / (n - w);
        }
        return result;
    }

    int median() const {
        assert(wins > 0);
        int l = 0, r = n;
        while (l + 1 < r) {
            int mid = (l + r) / 2;
            if (miss(mid) > 0.5L) {
                l = mid;
            } else {
                r = mid;
            }
        }
        return r;
    }
};

template <size_t size> void oracle(const char *label, const Group (&groups)[size]) {
    long double one = 1, fourteen = 1;
    int med = 1 << 30;
    for (const auto &g : groups) {
        if (g.wins == 0) {
            continue;
        }
        one = std::min(one, g.miss(1));
        fourteen = std::min(fourteen, g.miss(14));
        med = std::min(med, g.median());
    }
    printf("%s oracle best1 %.15Lg best14 %.15Lg median %d\n", label, 1 - one, 1 - fourteen, med);
}

struct Ranking {
    Group bins[168][13]{};

    void show(const char *label) const {
        Group total[13]{};
        int winners = 0;
        for (auto &row : bins) {
            for (int s = 0; s <= 12; ++s) {
                total[s].n += row[s].n;
                total[s].wins += row[s].wins;
                winners += row[s].wins;
            }
        }
        assert(winners == 20);
        int a = 0, s = 12;
        while (!total[s].wins) {
            a += total[s--].n;
        }
        Group tie = total[s];
        long double nullmiss = 1;
        for (auto &row : bins) {
            int all = 0, lower = 0, k = 0;
            for (int i = 0; i <= 12; ++i) {
                all += row[i].n;
                if (i < s) {
                    lower += row[i].n;
                }
                k += row[i].wins;
            }
            assert(k <= 1);
            if (k) {
                nullmiss *= (long double)lower / all;
            }
        }
        printf("%s score %d before %d tied %d reports %d expected %.12Lf median %d p14 %.15Lg tail "
               "%.15Lg\n",
               label, s, a, tie.n, tie.wins, a + (tie.n + 1.L) / (tie.wins + 1), a + tie.median(),
               1 - tie.miss(std::max(0, 14 - a)), 1 - nullmiss);
    }
};

// The direct control spends the same slots among candidates clearing k <= 64.
struct Panel {
    int size = 0, chosen = 0, passed = 0, direct = 0;

    void add(bool selected, int k) {
        ++size;
        chosen += selected;
        passed += k == 0;
        direct += k == 0 || k > 64;
    }
};

struct Comparison {
    Panel groups[2]{};
    Panel fine[4620]{};

    void add(int p, bool selected, int k) {
        groups[(p % 4) / 2].add(selected, k);
        fine[p % 4620].add(selected, k);
    }

    void finish(long double &uniform, long double &direct, long double &matched) const {
        for (const auto &group : groups) {
            assert(group.direct >= group.chosen && group.direct > 0);
            long double pairs = (long double)group.chosen * group.passed;
            uniform += pairs / group.size;
            direct += pairs / group.direct;
        }
        for (const auto &group : fine) {
            if (group.chosen) {
                matched += (long double)group.chosen * group.passed / group.size;
            }
        }
    }
};

struct Examples {
    int count = 0, p = 0, k = 0;
};

int main(int argc, char **argv) {
    assert(argc == 3);
    FILE *rows = fopen(argv[1], "rb"), *extra = fopen(argv[2], "rb");
    assert(rows && extra);
    std::vector<int> primes;
    for (int p = 3; p * p <= 450000000 + 12 * D; p += 2) {
        if (prime(p)) {
            primes.push_back(p);
        }
    }
    Ranking single, doubled, uniform;
    Group classes[8192]{}, counts[26]{};
    Examples proofs[8192]{};
    bool chosen[8192]{};
    for (int p : reports) {
        chosen[key(p, D, prime)] = true;
    }
    int selected = 0, passed = 0, record = 0;
    const int record_key = key(136279841, D, prime);
    long double expected = 0, direct = 0, matched = 0;
    auto scan = [&](int first, int high, bool historical) {
        int n = 0;
        for (int low = first; low < high; low += 1'000'000) {
            Comparison comparison;
            const int stop = std::min(low + 1'000'000, high);
            const int start = low - 12 * D + 1;
            std::vector<uint8_t> flags((stop + 12 * D - start + 1) / 2, 1);
            for (int q : primes) {
                int j = std::max(q * q, (start + q - 1) / q * q);
                if (j % 2 == 0) {
                    j += q;
                }
                for (int i = (j - start) / 2; i < (int)flags.size(); i += q) {
                    flags[i] = 0;
                }
            }
            auto test = [&](int x) { return flags[(x - start) / 2]; };
            for (int p = low + 1; p < stop; p += 2) {
                if (!test(p)) {
                    continue;
                }
                unsigned char r[7];
                const auto bytes = fread(r, 1, 7, rows);
                assert(bytes == 7);
                assert(r[0] + 256 * r[1] + 65536 * r[2] + 16777216 * r[3] == p);
                ++n;
                int mask = key(p, D, test);
                int s = __builtin_popcount(mask & 4095);
                int d = __builtin_popcount(key(p, 2 * D, test) & 4095);
                assert(s == r[4] && d == r[5]);
                if (historical) {
                    if (r[6] || p == 15113803) {
                        continue;
                    }
                    bool win = std::binary_search(reports, reports + 20, p);
                    int g = (p / 1'000'000) * 2 + (p % 4) / 2;
                    single.bins[g][s].add(win);
                    doubled.bins[g][d].add(win);
                    uniform.bins[g][0].add(win);
                    classes[mask].add(win);
                    counts[2 * s + (p % 4) / 2].add(win);
                } else {
                    int k = fgetc(extra);
                    assert(k >= 0 && k <= 128 && (k <= 32 ? k : 0) == r[6]);
                    if (r[6]) {
                        continue;
                    }
                    comparison.add(p, chosen[mask], k);
                    if (chosen[mask]) {
                        selected++;
                        passed += k == 0;
                        record += mask == record_key;
                    }
                    if (k == 0) {
                        continue;
                    }
                    auto &bucket = proofs[mask];
                    if (!bucket.count) {
                        bucket = {0, p, k};
                    }
                    ++bucket.count;
                }
            }
            if (!historical) {
                comparison.finish(expected, direct, matched);
            }
        }
        printf("First %d records %d\n", first, n);
    };
    scan(500000, 84000000, true);
    scan(333000000, 450000000, false);
    assert(fgetc(rows) == EOF && fgetc(extra) == EOF);
    fclose(rows);
    fclose(extra);
    printf("Selected %d passed %d record %d uniform %.9Lf direct %.9Lf matched %.9Lf\n", selected,
           passed, record, expected, direct, matched);
    single.show("D");
    doubled.show("2D");
    uniform.show("uniform");
    oracle("count", counts);
    oracle("mask", classes);
    int hits = 0, pairs = 0, distinct = 0;
    bool seen[8192]{};
    for (int p : reports) {
        assert(prime(p));
        int m = key(p, D, prime);
        auto z = proofs[m];
        uint64_t q = 2ULL * z.k * z.p + 1;
        printf("report %d key %d matches %d first %d k %d q %llu\n", p, m, z.count, z.p, z.k, q);
        if (!z.count) {
            continue;
        }
        ++hits;
        pairs += z.count;
        if (!seen[m]) {
            distinct += z.count;
        }
        seen[m] = true;
        assert(prime(z.p) && key(z.p, D, prime) == m);
        assert(divides(z.p, q) && !divides(z.p, q + 2));
    }
    printf("matched %d pairs %d distinct %d\n", hits, pairs, distinct);
    assert(distinct == selected - passed);
    int special = 334424399;
    uint64_t q = 2ULL * 25500 * special + 1;
    assert(prime(special) && divides(special, q) && !divides(special, q + 2));
    printf("special %d key %d q %llu\n", special, key(special, D, prime), q);
}
