// Independent bare-column replay. Row 1 is the least of the 13 values.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <vector>

#ifdef NDEBUG
#error Enable the witness checks
#endif

constexpr int first = 332192807, last = 536838145, period = 27720, step = 30030;
constexpr int rows = 13, all = (1 << rows) - 1;
constexpr std::array<int, 6> cuts{43, 100, 1000, 10000, 100000, 1000000};
using Counts = std::array<int, rows>;

int power(int a, int n, int q) {
    int y = 1;
    for (; n; n >>= 1) {
        if (n & 1) y = int(1LL*y*a % q);
        a = int(1LL*a*a % q);
    }
    return y;
}

struct Prime {
    int q, inv_step, inv_period;
};

std::vector<bool> sieve(int limit) {
    std::vector<bool> composite(limit+1);
    for (int q = 2; q <= limit/q; ++q) {
        if (composite[q]) continue;
        for (int v = q*q; v <= limit; v += q) composite[v] = true;
    }
    return composite;
}

std::vector<Prime> small_primes() {
    const auto composite = sieve(cuts.back());
    std::vector<Prime> primes;
    for (int q = 3; q <= cuts.back(); q += 2) {
        if (composite[q]) continue;
        if (q <= cuts[0]) assert(power(2, period, q) == 1);
        primes.push_back({q, power(step, q-2, q), power(period, q-2, q)});
    }
    return primes;
}

// For fixed u, sieve only p = u + period*k. Every sieving prime is below first.
std::vector<bool> exponents(int u, int k0, const std::vector<Prime>& primes) {
    std::vector<bool> keep((last-u)/period-k0+1, true);
    for (auto prime : primes) {
        const int q = prime.q;
        if (q > last/q) break;
        if (period % q == 0) continue;  // u is a unit.
        const int k = int(1LL*(q-u%q)*prime.inv_period % q);
        for (int i = (k+q-k0%q)%q; i < int(keep.size()); i += q) keep[i] = false;
    }
    return keep;
}

struct Witness {
    int p, row, q, delta;
};

// A hit at displacement d forbids every target row i with 1 <= i+d <= 13.
// A right/left shift covers that whole interval in a single operation.
int screen(int mask, int p, Prime prime, std::vector<Witness>& latest) {
    const int q = prime.q, n = power(2, p, q)-1;
    if (step % q == 0) return n ? mask : 0;
    const int shift = int(1LL*(q-n)*prime.inv_step % q);
    for (int d = shift-q; d < rows; d += q) {
        if (d <= -rows || d == 0) continue;
        const int hits = mask & (d > 0 ? all >> d : all << -d);
        mask ^= hits;
        if (hits && q > cuts[0] && (latest.empty() || q >= latest.front().q)) {
            if (!latest.empty() && q > latest.front().q) latest.clear();
            for (int i = 0; i < rows; ++i)
                if (hits & (1 << i)) latest.push_back({p, i+1, q, d});
        }
    }
    return mask;
}

bool divides(Witness w) {
    assert(w.delta && w.row+w.delta >= 1 && w.row+w.delta <= rows);
    return (power(2, w.p, w.q)-1 + step*w.delta) % w.q == 0;
}

// Verify the first later hit found by the segmented Python search.
void verify_final_pair(int p, int row) {
    constexpr int limit = 21'999'221;
    const auto composite = sieve(limit);
    std::vector<Witness> found;
    int mask = 1 << (row-1);
    for (int q = cuts.back()+1; q <= limit && mask; q += 2) {
        if (!composite[q]) mask = screen(mask, p, {q, power(step, q-2, q), 0}, found);
    }
    assert(!mask && found.size() == 1 && found[0].q == limit && found[0].delta == 4);
    assert(divides(found[0]));
    std::cout << "First later prime " << limit << " at row " << row+found[0].delta << '\n';
    ++found[0].delta;
    assert(!divides(found[0]));
}

int main() {
    const auto primes = small_primes();
    std::array<Counts, cuts.size()> counts{};
    std::array<int, cuts.size()> distinct{};
    std::vector<Witness> latest;
    std::vector<std::array<int, 2>> survivors;
    int classes = 0;
    for (int u = 1; u < period; ++u) {
        if (std::gcd(u, period) != 1) continue;
        int allowed = all;
        auto start = primes.begin();
        for (; start->q <= cuts[0]; ++start) allowed = screen(allowed, u, *start, latest);
        if (!allowed) continue;
        for (int i = 0; i < rows; ++i) classes += (allowed >> i) & 1;
        const int k0 = (first-u+period-1)/period;
        const auto keep = exponents(u, k0, primes);
        for (int k = 0; k < int(keep.size()); ++k) {
            if (!keep[k]) continue;
            const int p = u + period*(k0+k);
            int mask = allowed;
            auto it = start;
            for (size_t c = 0; c < cuts.size() && mask; ++c) {
                while (mask && it != primes.end() && it->q <= cuts[c])
                    mask = screen(mask, p, *it++, latest);
                distinct[c] += mask != 0;
                for (int i = 0; i < rows; ++i) counts[c][i] += (mask >> i) & 1;
            }
            for (int i = 0; i < rows; ++i)
                if (mask & (1 << i)) survivors.push_back({p, i+1});
        }
    }
    std::cout << "Row and class pairs through 43 " << classes << '\n';
    for (size_t c = 0; c < cuts.size(); ++c) {
        std::cout << cuts[c] << " rows";
        for (int n : counts[c]) std::cout << ' ' << n;
        std::cout << " pairs " << std::accumulate(counts[c].begin(), counts[c].end(), 0)
                  << " exponents " << distinct[c] << '\n';
        if (!distinct[c]) break;
    }
    assert(!latest.empty());
    for (auto w : latest) {
        assert(divides(w));
        std::cout << "Last p row q delta " << w.p << ' ' << w.row << ' '
                  << w.q << ' ' << w.delta << '\n';
        // Replace the obstructed neighbor with a different physical neighbor.
        int j = 1;
        while (j == w.row || j == w.row+w.delta) ++j;
        w.delta = j-w.row;
        assert(!divides(w));
    }
    std::cout << "Altered witnesses rejected " << latest.size() << '\n';
    std::sort(survivors.begin(), survivors.end());
    for (auto pair : survivors) std::cout << "Surviving p row " << pair[0] << ' ' << pair[1] << '\n';
    assert(survivors.size() == 1 && survivors[0][0] == 524378347 && survivors[0][1] == 2);
    verify_final_pair(survivors[0][0], survivors[0][1]);
}
