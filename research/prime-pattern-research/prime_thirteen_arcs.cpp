// Find the nearest prime quadratic paths sharing two rows of a prime progression.
// Build with clang++ -std=c++17 -O3 -Wall -Wextra. Pass the census CSV as argv[1].
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

using Word = std::uint64_t;
constexpr int limit = 536838145;
constexpr int ceiling = 2000000;
constexpr int saved = 14933623;
constexpr int wheel = 127;
using Rows = std::array<int, 13>;
std::vector<int> primes;

int divisor(int n) {
    if (n <= 1) return 1;
    for (int p : primes) {
        if (p*p > n) break;
        if (n%p == 0) return p;
    }
    return 0;
}

struct Key {
    int first, step, left, right, coefficient;
    auto rank() const { return std::tie(first, step, left, right, coefficient); }
    Rows values() const {
        Rows result;
        for (int i = 0; i < 13; ++i)
            result[i] = first+i*step+coefficient*(i-left)*(i-right);
        return result;
    }
};

struct Record {
    int count = 0, radius = ceiling;
    std::vector<Key> best;
    void offer(int score, int r, Key path) {
        if (score < count || (score == count && r > radius)) return;
        if (score > count || r < radius) {
            count = score;
            radius = r;
            best.clear();
        }
        best.push_back(path);
    }
    void report(const char *name) {
        std::sort(best.begin(), best.end(), [](const Key &a, const Key &b){
            return a.rank() < b.rank();
        });
        std::cout << name << " highest, radius bound, ties " << count << ' '
                  << radius << ' ' << best.size() << '\n';
        for (auto key : best) {
            std::cout << "Path " << key.first << ' ' << key.step << ' '
                      << key.left+1 << ' ' << key.right+1 << ' ' << key.coefficient << '\n';
            int hits = 0;
            for (int n : key.values()) {
                assert(n >= 1 && n <= limit);
                int factor = divisor(n);
                hits += factor == 0;
                std::cout << n;
                if (factor) std::cout << '/' << factor;
                std::cout << ' ';
            }
            assert(hits == count);
            std::cout << '\n';
        }
    }
};

// For a 64-bit block starting at h, remove a forbidden residue r with
// mask[(r-h) mod p]. Even the short periods include every repeat.
struct Filter {
    int prime;
    std::array<int, wheel> inverse{};
    std::array<Word, wheel> mask{};
    explicit Filter(int p): prime(p) {
        for (int i = 1; i < p; ++i)
            for (int j = 1; j < p; ++j)
                if (i*j%p == 1) inverse[i] = j;
        for (int j = 0; j < 64; ++j) mask[j%p] |= Word(1) << j;
    }
    void strike(Word *words, int blocks, const Rows &base, const Rows &slope,
                int low, int high) const {
        int p = prime;
        std::array<bool, wheel> seen{};
        for (int i = 0; i < 13; ++i) {
            int f = (slope[i]%p+p)%p;
            if (f == 0) continue; // Already prime at h=0.
            if (base[i]+std::min(low*slope[i], high*slope[i]) <= p)
                continue; // A small value could be p itself.
            int r = (p-base[i]%p)*inverse[f]%p;
            if (seen[r]) continue;
            seen[r] = true;
            int pos = (r-low%p+p)%p;
            const int stride = 64%p;
            for (int block = 0; block < blocks; ++block) {
                words[block] &= ~mask[pos];
                pos -= stride;
                if (pos < 0) pos += p;
            }
        }
    }
};

struct Search {
    Record original, nearest, endpoints;
    Record crossing, increasing;
    int positive = 0, negative = 0, sources = 0, both_fixed = 0;
    int wrapped = 0, sorted = 0;
    std::vector<Filter> filters;
    std::vector<Word> words;
    std::uint64_t screened = 0, tested = 0;
    std::array<int, 14> histogram{};
    std::array<int, 14> half_histogram{};
    int windows = 0;

    Search() {
        for (int p : primes) {
            if (p > wheel) break;
            filters.emplace_back(p);
        }
    }

    void wrapped_hit(Key key, int radius) {
        auto values = key.values();
        auto ordered = values;
        std::sort(ordered.begin(), ordered.end());
        if (std::adjacent_find(ordered.begin(), ordered.end()) != ordered.end()) return;
        int common = 0;
        for (int n : ordered)
            if (saved <= n && n <= saved+12*30030 && (n-saved)%30030 == 0) ++common;
        if (common != 2) return;
        ++wrapped;
        crossing.offer(13, radius, key);
        if (ordered == values) {
            ++sorted;
            increasing.offer(13, radius, key);
        }
    }

    void line(int a, int d, bool wrap, bool census) {
        ++windows;
        int prior = positive+negative;
        Rows base;
        for (int i = 0; i < 13; ++i) {
            base[i] = a+i*d;
            assert(divisor(base[i]) == 0 && base[i] <= limit);
        }
        assert(d%30030 == 0 && d/2 > wheel);
        bool on_saved = a == saved && d == 30030;
        for (int u = 0; u < 12; ++u) {
            for (int v = u+1; v < 13; ++v) {
                bool ends = u == 0 && v == 12;
                int radius = wrap ? limit : std::min((d-1)/2, ceiling);
                if (!wrap && !on_saved && !census)
                    radius = std::min(radius, ends ? endpoints.radius : nearest.radius);
                Rows slope;
                int norm = 0;
                for (int i = 0; i < 13; ++i) {
                    slope[i] = (i-u)*(i-v);
                    norm = std::max(norm, std::abs(slope[i]));
                }
                int low = -radius/norm, high = radius/norm;
                // Every interval contains zero, so integer division toward
                // zero gives a ceiling at the left and a floor at the right.
                for (int i = 0; i < 13; ++i) {
                    if (!slope[i]) continue;
                    int x = (1-base[i])/slope[i], y = (limit-base[i])/slope[i];
                    low = std::max(low, std::min(x,y));
                    high = std::min(high, std::max(x,y));
                }
                if (on_saved && !wrap) {
                    // Opposite parities allow half-integral coefficients for
                    // partial scores. An odd numerator makes six rows even.
                    if ((v-u)%2) {
                        for (int h = 1; h <= 2*radius/norm; h += 2) {
                            for (int sign : {-1, 1}) {
                                int hits = 0;
                                for (int i = 0; i < 13; ++i)
                                    hits += divisor(base[i]+sign*h*slope[i]/2) == 0;
                                ++half_histogram[hits];
                                assert(hits <= 7);
                            }
                        }
                    }
                    for (int h = low; h <= high; ++h) {
                        if (!h) continue;
                        Key key{a, d, u, v, h};
                        int hits = 0;
                        for (int n : key.values()) hits += divisor(n) == 0;
                        ++histogram[hits];
                        original.offer(hits, norm*std::abs(h), key);
                    }
                }
                if (low == high) continue;
                screened += high-low;
                int blocks = (high-low+64)/64;
                words.assign(blocks, ~Word(0));
                words[(-low)/64] &= ~(Word(1) << ((-low)%64));
                words.back() >>= blocks*64-(high-low+1);
                for (const auto &filter : filters)
                    filter.strike(words.data(), blocks, base, slope, low, high);
                for (int b = 0; b < blocks; ++b) {
                    for (Word live = words[b]; live; live &= live-1) {
                        ++tested;
                        int h = low+64*b+__builtin_ctzll(live);
                        assert(low <= h && h <= high && h);
                        Key key{a, d, u, v, h};
                        bool prime = true;
                        for (int i = 0; i < 13 && prime; ++i)
                            if (slope[i]) prime = divisor(base[i]+h*slope[i]) == 0;
                        if (!prime) continue;
                        if (wrap) {
                            wrapped_hit(key, norm*std::abs(h));
                            continue;
                        }
                        if (h > 0) ++positive;
                        else ++negative;
                        both_fixed += ends;
                        nearest.offer(13, norm*std::abs(h), key);
                        if (ends) endpoints.offer(13, norm*std::abs(h), key);
                    }
                }
            }
        }
        sources += (positive+negative > prior);
    }
};

int main(int argc, char **argv) {
    assert(argc == 2 || (argc == 3 && std::string(argv[2]) == "--census"));
    for (int i = 2; i*i <= limit; ++i)
        if (divisor(i) == 0) primes.push_back(i);
    std::ifstream file(argv[1]);
    std::string row;
    std::getline(file, row);
    Search search;
    while (std::getline(file, row)) {
        std::replace(row.begin(), row.end(), ',', ' ');
        std::istringstream in(row);
        int length, a, d, last;
        if (!(in >> length >> a >> d >> last)) return 1;
        assert(a+(length-1)*d == last && length >= 13);
        for (int i = 0; i <= length-13; ++i) search.line(a+i*d, d, false, argc == 3);
    }
    assert(search.windows == 596);
    std::cout << "Saved histogram (0..13):";
    for (int n : search.histogram) std::cout << ' ' << n;
    assert(search.original.count > 7);
    std::cout << "\nSaved half coefficients (0..13):";
    for (int n : search.half_histogram) std::cout << ' ' << n;
    std::cout << "\nScreened and tested " << search.screened << ' ' << search.tested << '\n';
    search.original.report("Saved");
    search.nearest.report("All");
    search.endpoints.report("Endpoints");
    if (argc == 3)
        std::cout << "Census positive, negative, windows, endpoints " << search.positive << ' '
                  << search.negative << ' ' << search.sources << ' ' << search.both_fixed << '\n';
    Search wide;
    wide.line(saved, 30030, true, false);
    std::cout << "Relaxed screened, tested, full, increasing " << wide.screened << ' '
              << wide.tested << ' ' << wide.wrapped << ' ' << wide.sorted << '\n';
    wide.crossing.report("Relaxed");
    wide.increasing.report("Increasing");
}
