// Independent search for quadratic bends of thirteen primes.
// Compile with clang++ -std=c++17 -O2 prime_thirteen_arcs_check.cpp.
// No arguments: saved line only. With two radii: all anchors, then
// endpoints through their respective radii in prime_thirteen.csv.
// With "relaxed": the saved line with no strip restriction.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace {
constexpr int last = 536838145;
constexpr int first = 14933623;
constexpr int step = 30030;
constexpr int infinity = std::numeric_limits<int>::max();
using Row = std::array<int, 13>;

int divisor(int n) {
    assert(n >= 1);
    if (n == 1) return 1;
    for (int d = 2; d*d <= n; ++d)
        if (n % d == 0) return d;
    return 0;
}

struct Shape {
    int u, v, peak = 0;
    Row offset{};
    Shape(int a, int b) : u(a), v(b) {
        // The offset polynomial vanishes at a,b, so is a scalar multiple
        // of this product. Divide by its fixed divisor to get all integral
        // sequences, including half-integral coefficients in the power basis.
        int g = 0;
        for (int i = 1; i <= 13; ++i) {
            offset[i-1] = (i-a)*(i-b);
            g = std::gcd(g, offset[i-1]);
        }
        assert(g == ((b-a)%2 ? 2 : 1));
        int interior = 0;
        for (int& w : offset) {
            w /= g;
            peak = std::max(peak, std::abs(w));
        }
        for (int i = 1; i < 13; ++i) interior = std::gcd(interior, offset[i]);
        assert(interior == 1);
    }
};

using Key = std::tuple<int, int, int, int, int, int>;  // R,A,D,u,v,second difference

void replay(Key key, int score, bool strips = true) {
    auto [radius, a, d, u, v, delta] = key;
    Row values{}, factors{};
    int peak = 0;
    for (int i = 1; i <= 13; ++i) {
        int twice = delta*(i-u)*(i-v);
        assert(twice%2 == 0);
        int bend = twice/2;
        assert((bend == 0) == (i == u || i == v));
        peak = std::max(peak, std::abs(bend));
        int value = a+(i-1)*d+bend;
        assert(value >= 1 && value <= last);
        values[i-1] = value;
        if (i >= 3) assert(value-2*values[i-2]+values[i-3] == delta);
        factors[i-1] = divisor(value);
    }
    assert(std::count(factors.begin(), factors.end(), 0) == score);
    assert(delta && peak == radius);
    if (strips) assert(2*peak < d);
    std::cout << "R A D u v second_difference " << radius << ' ' << a << ' ' << d
              << ' ' << u << ' ' << v << ' ' << delta << "\nvalues";
    for (int n : values) std::cout << ' ' << n;
    std::cout << "\ndivisors";
    for (int r : factors) std::cout << ' ' << r;
    std::cout << '\n';
}

void saved() {
    // A segmented sieve keeps the least prime divisor of each composite
    // in the original thirteen strips. Zero means prime.
    constexpr int bound = (step-1)/2;
    constexpr int start = first-bound, end = first+12*step+bound;
    std::vector<int> least(end-start+1);
    for (int p = 2; p*p <= end; ++p) {
        if (divisor(p)) continue;
        for (int n = ((start+p-1)/p)*p; n <= end; n += p)
            if (!least[n-start]) least[n-start] = p;
    }
    std::array<int, 14> exact{}, local{};
    Row threshold{};
    std::vector<Key> winners;
    int best = 0, distance = infinity;
    for (int u = 1; u < 13; ++u) {
        for (int v = u+1; v <= 13; ++v) {
            Shape shape(u, v);
            int cap = bound/shape.peak;
            for (int h = -cap; h <= cap; ++h) {
                if (h == 0) continue;
                Row factors{};
                for (int i = 0; i < 13; ++i) {
                    int index = first+i*step+h*shape.offset[i]-start;
                    int f = least[index];
                    factors[i] = f ? f : infinity;
                }
                std::sort(factors.begin(), factors.end());
                // For a universal upper bound of 13-k primes we need the
                // k-th smallest witness on every path, including this one.
                for (int i = 0; i < 13; ++i)
                    threshold[i] = std::max(threshold[i], factors[i]);
                int score = std::count(factors.begin(), factors.end(), infinity);
                ++exact[score];
                ++local[factors.end()-std::upper_bound(factors.begin(), factors.end(), 13)];
                int radius = std::abs(h)*shape.peak;
                if (score > best || (score == best && radius < distance)) {
                    best = score;
                    distance = radius;
                    winners.clear();
                }
                if (score == best && radius == distance) {
                    int delta = h*(shape.offset[2]-2*shape.offset[1]+shape.offset[0]);
                    winners.emplace_back(radius, first, step, u, v, delta);
                }
            }
        }
    }
    std::cout << "Saved bends " << std::accumulate(exact.begin(), exact.end(), 0)
              << "\nscore exact through13\n";
    for (int i = 0; i <= 13; ++i)
        std::cout << i << ' ' << exact[i] << ' ' << local[i] << '\n';
    for (int i = 0; i < 13 && threshold[i] != infinity; ++i)
        std::cout << "At most " << 12-i << " using divisors through " << threshold[i] << '\n';
    std::cout << "Best, all maxima, nearest ties " << best << ' '
              << exact[best] << ' ' << winners.size() << '\n';
    for (auto key : winners) replay(key, best);
}

constexpr int period = step/2;  // 3*5*7*11*13

struct Window {
    int start, stride, inverse;
};

std::vector<Window> windows() {
    std::ifstream csv("prime_thirteen.csv");
    std::string record;
    std::getline(csv, record);
    std::vector<Window> data;
    while (std::getline(csv, record)) {
        std::replace(record.begin(), record.end(), ',', ' ');
        std::istringstream row(record);
        int length, a, d, end;
        assert(row >> length >> a >> d >> end);
        assert(length >= 13 && a > 13 && d%step == 0);
        assert(end == a+(length-1)*d && end <= last);
        for (int i = 0; i < length; ++i) assert(!divisor(a+i*d));
        int inverse = 1;
        while (inverse < period && inverse*(a%period)%period != 1) ++inverse;
        assert(inverse < period);
        for (int i = 0; i <= length-13; ++i)
            data.push_back({a+i*d, d, inverse});
    }
    assert(data.size() == 596);
    return data;
}

using Wheel = std::array<bool, period>;

Wheel allowed(const Shape& shape) {
    // For all primes, h must be even. The gcd over rows 2..13 is 1,
    // and each value there exceeds 13, so odd h makes a composite.
    // Put k=h/2. Normalize by A, a unit modulo every factor of period.
    // Omit row one from the wheel to keep even single-digit primes.
    Wheel valid{};
    for (int r = 0; r < period; ++r) {
        valid[r] = true;
        for (int i = 1; i < 13; ++i) {
            if (std::gcd(period, 1+2*r*shape.offset[i]) != 1) {
                valid[r] = false;
                break;
            }
        }
    }
    return valid;
}

bool prime(int n) {
    if (n < 2) return false;
    if (n%2 == 0) return n == 2;
    // Fermat failure proves rejection. Every accepted number also
    // passes complete trial division. Reduced products fit in 64 bits.
    std::uint64_t x = 2, acc = 1;
    for (int j = n-1; j; j >>= 1) {
        if (j%2) acc = acc*x%n;
        x = x*x%n;
    }
    return acc == 1 && divisor(n) == 0;
}

bool all_prime(int a, int d, const Shape& shape, int h) {
    int left = a+h*shape.offset[0], right = a+12*d+h*shape.offset[12];
    if (left < 1 || right > last) return false;
    // Within a strict half-step of each original entry, order cannot
    // change. The anchors were already checked when reading the CSV.
    for (int i = 0; i < 13; ++i)
        if (shape.offset[i] && !prime(a+i*d+h*shape.offset[i])) return false;
    return true;
}

void grid(const std::vector<Window>& data, int limit, bool endpoints) {
    assert(0 < limit && limit <= 2000000);
    std::vector<Key> hits;
    long long bends = 0, survivors = 0;
    for (int u = 1; u < 13; ++u) {
        for (int v = u+1; v <= 13; ++v) {
            if (endpoints && (u != 1 || v != 13)) continue;
            Shape shape(u, v);
            Wheel valid = allowed(shape);
            for (auto [a, d, inverse] : data) {
                int cap = std::min(limit, (d-1)/2)/(2*shape.peak);
                bends += 2*cap;
                for (int k = -cap; k <= cap; ++k) {
                    if (!k || !valid[((k%period+period)*inverse)%period]) continue;
                    ++survivors;
                    int h = 2*k;
                    if (!all_prime(a, d, shape, h)) continue;
                    int delta = h*(shape.offset[2]-2*shape.offset[1]+shape.offset[0]);
                    hits.emplace_back(std::abs(h)*shape.peak, a, d, u, v, delta);
                }
            }
        }
    }
    std::sort(hits.begin(), hits.end());
    std::cout << (endpoints ? "Endpoints" : "Free") << " radius, parity cases,"
              << " wheel survivors, hits " << limit << ' ' << bends << ' '
              << survivors << ' ' << hits.size() << '\n';
    for (auto key : hits) replay(key, 13);
}

std::vector<bool> odd_primes() {
    // Index n/2 stores the primality of odd n. Mark each segment from
    // p^2 or its first odd multiple of p, whichever is greater.
    std::vector<bool> flags(last/2+1, true);
    flags[0] = false;
    constexpr int block = 1 << 19;
    for (int left = 1; left <= last; left += block) {
        int right = std::min(left+block-2, last);
        for (int p = 3; p*p <= right; p += 2) {
            if (!flags[p/2]) continue;
            int start = std::max(p*p, ((left+p-1)/p)*p);
            if (start%2 == 0) start += p;
            for (int n = start; n <= right; n += 2*p) flags[n/2] = false;
        }
    }
    return flags;
}

void report_relaxed(const char* label, std::vector<Key>& hits) {
    std::sort(hits.begin(), hits.end());
    std::cout << label << " count " << hits.size() << '\n';
    for (auto key : hits) {
        if (std::get<0>(key) != std::get<0>(hits.front())) break;
        replay(key, 13, false);
    }
}

void relaxed() {
    auto flags = odd_primes();
    for (int i = 0; i < 13; ++i) assert(flags[(first+i*step)/2]);
    std::vector<Key> hits, increasing;
    long long checked = 0;
    for (int u = 1; u < 13; ++u) {
        for (int v = u+1; v <= 13; ++v) {
            Shape shape(u, v);
            std::vector<int> moved;
            int odd = 0;
            for (int i = 0; i < 13; ++i) {
                if (shape.offset[i]) moved.push_back(i);
                if (shape.offset[i]%2) ++odd;
            }
            // Odd h makes at least two entries even. Distinct primes
            // can include at most one even value, so h must be even.
            assert(odd >= 2);
            std::sort(moved.begin(), moved.end(), [&](int i, int j) {
                return std::abs(shape.offset[i]) < std::abs(shape.offset[j]);
            });
            for (int sign : {-1, 1}) {
                int cap = infinity;
                for (int i : moved) {
                    int slope = 2*sign*shape.offset[i];
                    int base = first+i*step;
                    int room = slope > 0 ? last-base : base-1;
                    cap = std::min(cap, room/std::abs(slope));
                }
                checked += cap;
                for (int k = 1; k <= cap; ++k) {
                    int h = 2*sign*k;
                    bool valid = true;
                    for (int i : moved) {
                        int n = first+i*step+h*shape.offset[i];
                        if (!flags[n/2]) {
                            valid = false;
                            break;
                        }
                    }
                    if (!valid) continue;
                    Row values{};
                    for (int i = 0; i < 13; ++i) {
                        values[i] = first+i*step+h*shape.offset[i];
                        assert(divisor(values[i]) == 0);
                        for (int j = 0; j < i; ++j)
                            if (values[i] == values[j]) valid = false;
                        if (shape.offset[i])
                            for (int j = 0; j < 13; ++j)
                                if (values[i] == first+j*step) valid = false;
                    }
                    if (!valid) continue;
                    Key key{std::abs(h)*shape.peak, first, step, u, v,
                            values[2]-2*values[1]+values[0]};
                    hits.push_back(key);
                    if (std::is_sorted(values.begin(), values.end())) increasing.push_back(key);
                }
            }
        }
    }
    std::cout << "Relaxed even-h bends " << checked << '\n';
    report_relaxed("Relaxed", hits);
    report_relaxed("Increasing", increasing);
}
} // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "relaxed") {
        relaxed();
        return 0;
    }
    assert(argc == 1 || argc == 3);
    saved();
    if (argc == 3) {
        auto data = windows();
        grid(data, std::stoi(argv[1]), false);
        grid(data, std::stoi(argv[2]), true);
    }
}
