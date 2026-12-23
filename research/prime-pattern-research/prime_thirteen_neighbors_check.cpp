// Replay the neighbor census with an interval sieve and explicit pairs of bands.
// clang++ -O3 -std=c++17 prime_thirteen_neighbors_check.cpp -o /tmp/neighbor-check
// Run from the directory containing prime_thirteen.csv. All masks use bit 0 for row one.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error This replay needs assertions enabled.
#endif

using namespace std;
constexpr int top = 536838145, saved = 14933623, step = 30030;
constexpr int rows = 13, all_rows = (1 << rows)-1;
using Masks = array<int,3>;   // survived 13, survived 719, proven prime
using Strip = vector<unsigned char>;

bool prime(int n) {
    if (n < 2) return false;
    if (n%2 == 0) return n == 2;
    for (int k = 3; k*k <= n; k += 2)
        if (n%k == 0) return false;
    return true;
}

int direct_mask(int a, int gap, int x) {
    int mask = 0;
    for (int i = 0; i < rows; ++i)
        if (prime(a+i*gap+x)) mask |= 1 << i;
    return mask;
}

// Process divisors from largest to smallest. The last write comes from the
// least prime factor. Starting at p^2 keeps p itself, even on the first row.
Strip sieve(int low, int high, const vector<int>& primes) {
    assert(1 <= low && low <= high && high <= top);
    Strip strip(high-low+1, 3);
    if (low == 1) strip[0] = 0;
    for (int p : primes) {
        if (p*p > high) continue;
        int first = max(p*p, (low+p-1)/p*p);
        unsigned char level = (p > 13) + (p > 719);
        for (int n = first; n <= high; n += p)
            strip[n-low] = level;
    }
    return strip;
}

Masks column(const array<Strip,rows>& bands, int index) {
    Masks mask{};
    for (int i = 0; i < rows; ++i) {
        int level = bands[i][index];
        for (int k = 0; k < 3; ++k)
            mask[k] |= (level > k) << i;
    }
    return mask;
}

// Examine pairs in increasing radius. Compare each band to all earlier
// offsets large enough in population to supply the missing rows. Keep
// repeated masks because their offsets represent different minimizing pairs.
struct SignedPairs {
    array<vector<pair<int,int>>,rows+1> by_count;
    int radius = 0;

    void visit(int a, int gap, int x, int mask) {
        if (radius && abs(x) > radius) return;
        int count = __builtin_popcount(mask);
        for (int n = rows-count; n <= rows; ++n) {
            for (auto [y, other] : by_count[n]) {
                if ((mask | other) != all_rows) continue;
                radius = abs(x);
                if (a != saved && radius != 22) return;
                int first = min(x,y), second = max(x,y);
                assert(mask == direct_mask(a,gap,x) && other == direct_mask(a,gap,y));
                cout << "P " << a << ' ' << gap << ' ' << first << ' ' << second
                     << ' ' << (x < y ? mask : other) << ' ' << (x < y ? other : mask) << '\n';
            }
        }
        by_count[count].emplace_back(x, mask);
    }
};

void scan(int a, int gap, const vector<int>& primes, bool extended) {
    int limit = extended ? saved-1 : min({15014, a-1, top-a-12*gap});
    assert(limit > 0 && direct_mask(a,gap,0) == all_rows);
    int one = 0, both = 0, near = 0;
    if (!extended) {
        for (int i = 0; i < rows; ++i) {
            int center = a+i*gap, left = 1, right = 1;
            while (left <= limit && !prime(center-left)) ++left;
            while (right <= limit && !prime(center+right)) ++right;
            assert(left <= limit && right <= limit);
            one = max(one, min(left,right));
            both = max({both,left,right});
            near += min(left,right) <= 6;
            if (a == saved)
                cout << "N " << center << ' ' << left << ' ' << right << '\n';
        }
    }
    int eligible = 0, coprime = 0, best = 0;
    Masks passed{}, cells{};
    SignedPairs pairs;
    // A collision between positions requires d or 2d to equal a difference
    // of two centers. Beyond 12 steps the three lists are disjoint.
    auto collision = [gap](int x) { return x <= 12*gap && x%gap == 0; };
    constexpr int batch = 32768;
    for (int start = 1; start <= limit; start += batch) {
        int stop = min(limit, start+batch-1);
        array<Strip,rows> left, right;
        for (int i = 0; i < rows; ++i) {
            int p = a+i*gap;
            left[i] = sieve(p-stop,p-start,primes);
            right[i] = sieve(p+start,p+stop,primes);
        }
        for (int d = start; d <= stop; ++d) {
            if (collision(d) || collision(2*d)) continue;
            ++eligible;
            coprime += gcd(a-d,gap) == 1 && gcd(a+d,gap) == 1;
            Masks minus = column(left,stop-d), plus = column(right,d-start);
            for (int k = 0; k < 3; ++k) {
                if ((minus[k] | plus[k]) == all_rows) {
                    ++passed[k];
                    cells[k] += __builtin_popcount(minus[k]) + __builtin_popcount(plus[k]);
                }
            }
            int u = minus[2], v = plus[2];
            if (!extended && !pairs.radius) {
                pairs.visit(a,gap,-d,u);
                pairs.visit(a,gap,d,v);
            }
            best = max(best,__builtin_popcount(u | v));
            if ((u | v) == all_rows) {
                assert(direct_mask(a,gap,-d) == u && direct_mask(a,gap,d) == v);
                cout << (extended ? "E " : "H ") << a << ' ' << gap << ' '
                     << d << ' ' << u << ' ' << v << '\n';
            }
        }
    }
    if (!extended)
        cout << "W " << a << ' ' << gap << ' ' << one << ' ' << both << ' ' << near
             << ' ' << pairs.radius << ' ' << best << '\n';
    cout << (extended ? "X " : "S ") << a << ' ' << gap << ' ' << eligible << ' ' << coprime;
    for (int k = 0; k < 3; ++k) cout << ' ' << passed[k] << ' ' << cells[k];
    cout << '\n';
}

int main() {
    vector<int> primes;
    for (int k = 2; k*k <= top; ++k)
        if (prime(k)) primes.push_back(k);
    reverse(primes.begin(), primes.end());

    ifstream input("prime_thirteen.csv");
    string header;
    getline(input,header);
    assert(header == "length,first,step,last" || header == "length,first,step,last\r");
    vector<pair<int,int>> windows;
    int length, a, gap, end, runs = 0;
    char c1,c2,c3;
    while (input >> length >> c1 >> a >> c2 >> gap >> c3 >> end) {
        assert(c1 == ',' && c2 == ',' && c3 == ',');
        assert(length >= 13 && gap%step == 0 && a+(length-1)*gap == end);
        for (int j = 0; j+rows <= length; ++j)
            windows.emplace_back(a+j*gap,gap);
        ++runs;
    }
    sort(windows.begin(),windows.end());
    assert(input.eof() && runs == 494 && windows.size() == 596);
    assert(adjacent_find(windows.begin(),windows.end()) == windows.end());
    assert(binary_search(windows.begin(),windows.end(),make_pair(saved,step)));
    for (auto [first, delta] : windows) scan(first,delta,primes,false);
    scan(saved,step,primes,true);
}
