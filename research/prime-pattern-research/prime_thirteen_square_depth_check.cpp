// Independent depth-14 census for the two residue triangles with third seed 3.
// Test integer representability first, then prime generation on all survivors.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <utility>
#include <vector>

namespace {
using Integer = std::int64_t;
using Pair = std::pair<int, int>;
constexpr int N = 1 << 14;
constexpr int center = 14'933'623;
constexpr int step = 30'030;
constexpr int last = center + 12*step + 6;
constexpr int cap = 30'227'603;
constexpr int min_half = (last-3)/2 + 1;
constexpr int max_half = (cap-3)/2;

struct Cell {
    int u;       // (prime - 3)/2
    int x_cost;
    int y_cost;
};

std::vector<bool> sieve() {
    std::vector<bool> prime(cap+1, true);
    prime[0] = prime[1] = false;
    for (int p = 2; p*p <= cap; ++p) {
        if (!prime[p]) continue;
        for (int j = p*p; j <= cap; j += p) prime[j] = false;
    }
    return prime;
}

std::vector<Cell> targets(const std::vector<bool>& prime) {
    std::vector<Cell> cells;
    int ones = 0;
    for (int row = 0; row <= 12; ++row) {
        const int mid = center + step*row;
        assert(prime[mid]);
        if (row == 0 || row == 12) assert(prime[mid-6] && prime[mid+6]);
        for (int t = mid-6; t <= mid+6; ++t) {
            if (!prime[t]) continue;
            const int residue = t % 3;
            assert(residue == 1 || residue == 2);
            cells.push_back({(t-3)/2, residue, 3-residue});
            ones += residue == 1;
        }
    }
    assert(cells.size() == 35 && ones == 23);
    return cells;
}

// Return -1 if the proposed d is smaller than the actual gcd.
int inverse(int p, int q) {
    int a = p, b = q;
    Integer u = 1, v = 0;
    while (b) {
        const int quotient = a/b;
        const int rem = a%b;
        a = b;
        b = rem;
        const Integer next = u - quotient*v;
        u = v;
        v = next;
    }
    if (a != 1) return -1;
    return int((u%q + q) % q);
}

// With P=(x-3)/(2d), Q=(y-3)/(2d), every representation has
// iP+jQ=(N/d)U. Check all possible i, even when Q is below N.
bool fits(int p, int q, int m, const std::vector<Cell>& cells) {
    const int inv = inverse(p, q);
    if (inv < 0) return false;
    const Integer unit = (Integer(m)*inv) % q;
    for (const Cell& cell : cells) {
        const Integer value = Integer(m)*cell.u;
        bool found = false;
        for (Integer i = (unit*cell.u) % q; cell.x_cost*i <= N; i += q) {
            const Integer rest = value - p*i;
            if (rest < 0) break;
            assert(rest % q == 0);
            const Integer j = rest/q;
            if (cell.x_cost*i + cell.y_cost*j <= N) {
                found = true;
                break;
            }
        }
        if (!found) return false;
    }
    return true;
}

// For small d, project onto the x-coordinate while fixing the seed y.
// Q > 3N. Equal U-gaps have equal i-increments, since their difference
// is a multiple of Q and has magnitude at most 2N. Write a for the
// increment for U-gap 3, b for gap 15015. Both end rows include U±3,
// so 2|a|+12|b| <= N. Also 5005a-b=kQ. Enumerate k, not the x seeds.
void project(int d, int q, const std::vector<Cell>& cells,
             const std::vector<bool>& prime, std::vector<Pair>& hits) {
    assert(q > 3*N);
    const int m = N/d;
    const int limit = (5005*(N/2) + N/12)/q;
    const int low = (min_half+d-1)/d, high = max_half/d;
    for (int k = -limit; k <= limit; ++k) {
        // |b| <= N/12 < 5005/2 fixes a by nearest-integer rounding.
        const int a = (k*q + (k < 0 ? -2502 : 2502))/5005;
        const int b = 5005*a - k*q;
        if (2*std::abs(a) + 12*std::abs(b) > N) continue;
        // aP = 3m mod Q. Eliminate P from every cell at once:
        // aU = 3i mod Q, and 0 <= 3i < Q. No inverse is needed.
        int smallest = N+1;
        Integer value = 0;
        bool valid = true;
        for (const Cell& cell : cells) {
            Integer residue = Integer(a)*cell.u % q;
            if (residue < 0) residue += q;
            if (residue % 3 || cell.x_cost*residue > 3*N) {
                valid = false;
                break;
            }
            const int i = int(residue/3);
            if (i > 0 && i < smallest) {
                smallest = i;
                value = Integer(m)*cell.u;
            }
        }
        // If every i were zero, Q would divide 3m by the first triple.
        if (!valid || smallest > N) continue;
        // Recover P by integer division at the smallest nonzero i.
        // Bound j using the allowed interval for P, then recheck all cells.
        const Integer lower = std::max<Integer>(0, value - Integer(smallest)*high);
        const Integer upper = value - Integer(smallest)*low;
        for (Integer j = (lower+q-1)/q; j <= N && j*q <= upper; ++j) {
            const Integer rem = value-j*q;
            if (rem % smallest) continue;
            const int p = int(rem/smallest);
            assert(low <= p && p <= high);
            const int x = 3+2*d*p;
            if (x%3 == 1 && prime[x] && fits(p, q, m, cells))
                hits.emplace_back(x, 3+2*d*q);
        }
    }
}

std::vector<Pair> census(int d, const std::vector<Cell>& cells, const std::vector<bool>& prime) {
    const int first = (min_half+d-1)/d, end = max_half/d;
    std::vector<int> xs;
    if (d >= 128) {
        for (int p = first; p <= end; ++p) {
            const int x = 3+2*d*p;
            if (x%3 == 1 && prime[x]) xs.push_back(p);
        }
    }
    std::vector<Pair> hits;
    for (int q = first; q <= end; ++q) {
        const int y = 3+2*d*q;
        if (y%3 != 2 || !prime[y]) continue;
        if (d <= 64) {
            project(d, q, cells, prime, hits);
        } else {
            for (int p : xs) {
                if (fits(p, q, N/d, cells)) hits.emplace_back(3+2*d*p, y);
            }
        }
    }
    std::sort(hits.begin(), hits.end());
    assert(std::adjacent_find(hits.begin(), hits.end()) == hits.end());
    std::cout << "d " << d << " pairs " << hits.size() << '\n';
    for (auto [x, y] : hits) std::cout << d << ' ' << x << ' ' << y << '\n';
    return hits;
}

// Pair each newly available prime only with earlier entries. Freeze the
// upper index at the start of each round, including when several new
// entries share an average. The visibility map is reused between pairs.
std::size_t propagate(int x, int y, const std::vector<Cell>& cells,
                      const std::vector<bool>& prime, std::vector<bool>& visible) {
    std::vector<int> known = {3, x, y};
    for (int p : known) visible[p] = true;
    std::vector<int> arrival(cells.size(), 0);
    std::size_t first = 0;
    for (int round = 1; round <= 13 && first < known.size(); ++round) {
        const std::size_t stop = known.size();
        for (std::size_t a = first; a < stop; ++a) {
            const int p = known[a];
            for (std::size_t b = 0; b < a; ++b) {
                const int middle = (p + known[b])/2;
                if (!prime[middle] || visible[middle]) continue;
                visible[middle] = true;
                known.push_back(middle);
            }
        }
        first = stop;
        for (std::size_t i = 0; i < cells.size(); ++i) {
            const int t = 3+2*cells[i].u;
            if (!arrival[i] && visible[t]) arrival[i] = round;
        }
    }

    // Reachability in round 14 needs only the reflected partners of each
    // missing prime. Do not allow a newly reached target to help another.
    for (std::size_t i = 0; i < cells.size(); ++i) {
        if (arrival[i]) continue;
        const int t = 3+2*cells[i].u;
        for (int p : known) {
            const int q = 2*t-p;
            if (p < q && q <= cap && visible[q]) {
                arrival[i] = 14;
                break;
            }
        }
    }
    const auto missing = std::count(arrival.begin(), arrival.end(), 0);
    if (missing < int(cells.size())) {
        std::cout << "Triple 3 " << x << ' ' << y << " known after 13 " << known.size()
                  << " distinct hits " << cells.size()-missing << " (target, first round)";
        for (std::size_t i = 0; i < cells.size(); ++i) {
            if (arrival[i]) std::cout << " (" << 3+2*cells[i].u << ',' << arrival[i] << ')';
        }
        std::cout << '\n';
    }
    assert(missing > 0);
    for (int p : known) visible[p] = false;
    return known.size();
}
}  // namespace

int main() {
#ifdef NDEBUG
    std::cerr << "Enable assertions for the depth check.\n";
    return 1;
#endif
    const auto prime = sieve();
    const auto cells = targets(prime);
    std::vector<bool> visible(cap+1, false);
    std::size_t survivors = 0, peak = 0;
    for (int d = 1; d <= N; d *= 2) {
        const auto pairs = census(d, cells, prime);
        survivors += pairs.size();
        for (auto [x, y] : pairs)
            peak = std::max(peak, propagate(x, y, cells, prime, visible));
    }
    std::cout << "Triangle survivors " << survivors << " peak through 13 " << peak << '\n';
}
