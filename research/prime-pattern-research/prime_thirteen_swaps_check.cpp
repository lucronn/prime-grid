// Independent scalar replay of the symmetric side-prime census.
// From the directory containing prime_thirteen.csv, run with no arguments.
// Output: start step distance left_mask right_mask. Bit zero is the first row.
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error This replay requires assertions.
#endif

namespace {
constexpr int top = 536838145;
constexpr int rows = 13;
constexpr int wheel = 30030;
using Window = std::pair<int, int>;

// A center is odd, so an odd distance fails on row two, where
// both neighbors are even and the smaller is at least 1 + step.
std::vector<bool> sieve_odds() {
    std::vector<bool> prime(top / 2 + 1, true);
    prime[0] = false;
    for (int p = 3; p*p <= top; p += 2) {
        if (!prime[p / 2]) continue;
        for (int n = p*p; n <= top; n += 2*p) prime[n / 2] = false;
    }
    return prime;
}

std::vector<Window> read_windows(const std::vector<bool>& prime) {
    std::ifstream input("prime_thirteen.csv");
    std::string line;
    assert(std::getline(input, line) && line.find("length,first,step,last") == 0);
    std::vector<Window> windows;
    int runs = 0;
    while (std::getline(input, line)) {
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream fields(line);
        int length, first, step, last;
        assert(fields >> length >> first >> step >> last);
        assert(length >= rows && first > 13 && first % 2 == 1);
        assert(step > 0 && step % wheel == 0);
        assert(first + (length-1)*step == last && last <= top);
        for (int i = 0; i < length; ++i) assert(prime[(first+i*step) / 2]);
        for (int i = 0; i <= length-rows; ++i) windows.emplace_back(first+i*step, step);
        ++runs;
    }
    assert(input.eof() && runs == 494 && windows.size() == 596);
    assert(std::set<Window>(windows.begin(), windows.end()).size() == windows.size());
    return windows;
}

struct Hit {
    int distance, left, right;
};

void scan(int start, int step, const std::vector<Window>& windows,
          const std::vector<bool>& prime) {
    const int limit = std::min(start-1, top-start-(rows-1)*step);
    std::vector<Hit> hits;
    auto visit = [&](int d) {
        int left = 0, right = 0;
        for (int i = 0; i < rows; ++i) {
            const int p = start + i*step;
            const bool l = prime[(p-d) / 2];
            const bool r = prime[(p+d) / 2];
            if (!l && !r) return;
            left |= int(l) << i;
            right |= int(r) << i;
        }
        // A collision with a center gives d = k*step, and a collision
        // between side columns gives 2*d = k*step, with 1 <= k <= 12.
        if (d <= (rows-1)*step && d % step == 0) return;
        if (2*d <= (rows-1)*step && (2*d) % step == 0) return;
        hits.push_back({d, left, right});
    };

    auto passes_wheel = [start](int d) {
        return std::gcd(start-d, wheel) == 1 && std::gcd(start+d, wheel) == 1;
    };
    std::vector<int> offsets;
    for (int r = 2; r <= wheel; r += 2) {
        if (passes_wheel(r)) offsets.push_back(r);
    }
    assert(offsets.size() == 1485);
    for (int base = 0; base < limit; base += wheel) {
        for (int offset : offsets) {
            if (base + offset > limit) break;
            visit(base + offset);
        }
    }

    // Outside the wheel one whole column has a divisor <= 13.
    // Either the other column is a complete window in the census,
    // or the first left site itself equals that small prime.
    std::set<int> exceptions;
    for (const auto& [other, gap] : windows) {
        if (gap == step) exceptions.insert(std::abs(other-start));
    }
    for (int p : {3, 5, 7, 11, 13}) exceptions.insert(start-p);
    for (int d : exceptions) {
        if (d > 0 && d <= limit && !passes_wheel(d)) visit(d);
    }
    std::sort(hits.begin(), hits.end(), [](const Hit& x, const Hit& y) {
        return x.distance < y.distance;
    });
    int previous = 0;
    for (const auto& hit : hits) {
        assert(hit.distance > previous);
        previous = hit.distance;
        std::cout << start << ' ' << step << ' ' << hit.distance << ' '
                  << hit.left << ' ' << hit.right << '\n';
    }
}
}  // namespace

int main() {
    std::ios::sync_with_stdio(false);
    const auto prime = sieve_odds();
    const auto windows = read_windows(prime);
    for (const auto& [start, step] : windows) scan(start, step, windows, prime);
    std::cout.flush();
    return std::cout ? 0 : 1;
}
