// Exact single-anchor maxima inside the original rows.
// For offsets Q(t) use the first increment 2b and second increment 2h
// at a fixed original row. All excluded parity patterns score at most 7.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <tuple>
#include <vector>

constexpr int A = 14933623, D = 30030, R = (D-1)/2;

int main() {
    constexpr int bottom = A-R, top = A+12*D+R;
    std::vector<unsigned char> prime(top-bottom+1, 1);
    for (int q = 2; q*q <= top; ++q)
        for (int n = (bottom+q-1)/q*q; n <= top; n += q)
            prime[n-bottom] = 0;
    int best = 0, shortest = R;
    std::array<int, 14> histogram{};
    std::vector<std::tuple<int, int, int>> records;
    for (int anchor = 0; anchor < 13; ++anchor) {
        // Q(0)-2Q(6)+Q(12)=72h in absolute row coordinates.
        for (int h = -R/18; h <= R/18; ++h) {
            if (h == 0) continue;
            int lo = -R, hi = R;
            for (int i = 0; i < 13 && lo <= hi; ++i) {
                int t = i-anchor;
                if (!t) continue;
                // |2b+h(t-1)| <= floor(R/|t|).
                int room = R/std::abs(t);
                int lhs = -room-h*(t-1), rhs = room-h*(t-1);
                lo = std::max(lo, lhs/2+(lhs%2 > 0));
                hi = std::min(hi, rhs/2-(rhs%2 < 0));
            }
            for (int b = lo; b <= hi; ++b) {
                int root = h-2*b;
                if (root%h == 0 && root && 0 <= anchor+root/h && anchor+root/h < 13)
                    continue;
                int score = 0, radius = 0;
                for (int i = 0; i < 13; ++i) {
                    int t = i-anchor;
                    int x = t*(2*b+h*(t-1));
                    radius = std::max(radius, std::abs(x));
                    assert(std::abs(x) <= R && (x == 0) == (t == 0));
                    score += prime[A+D*i+x-bottom];
                }
                ++histogram[score];
                if (score < best || (score == best && radius > shortest)) continue;
                if (score > best || radius < shortest) {
                    records.clear();
                    best = score;
                    shortest = radius;
                }
                records.emplace_back(anchor, b, h);
            }
        }
    }
    assert(best > 7);
    std::cout << "All-odd histogram (0..13):";
    for (int count : histogram) std::cout << ' ' << count;
    std::cout << "\nBest, radius, ties: " << best << ' ' << shortest << ' ' << records.size() << '\n';
    for (auto [anchor, b, h] : records) {
        std::cout << "Fixed row, first increment, second difference "
                  << anchor+1 << ' ' << 2*b << ' ' << 2*h << '\n';
        for (int i = 0; i < 13; ++i) {
            int t = i-anchor;
            int n = A+D*i+t*(2*b+h*(t-1));
            std::cout << n;
            for (int q = 2; q*q <= n; ++q) {
                if (n%q) continue;
                std::cout << '/' << q;
                break;
            }
            std::cout << ' ';
        }
        std::cout << '\n';
    }
}
