// Exchange up to seven of the saved primes with all three power sums fixed.
// Compile as C++17, with assertions. Each output row contains the sorted
// one-based rows being removed, then the sorted primes being inserted.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <unordered_map>
#include <vector>

#ifdef NDEBUG
#error Keep the checks enabled
#endif

namespace {
using I = std::int64_t;
using Points = std::array<int, 7>;
using Sums = std::array<I, 3>;
constexpr int center = 15113803, unit = 210, step = 143;
constexpr I square = step*step, cube = square*step;

bool prime(int n) {
    for (int k = 2; k*k <= n; ++k)
        if (n % k == 0) return false;
    return n >= 2;
}

I mod(I x, I m) {
    return (x % m + m) % m;
}

Sums add(Sums s, I y) {
    return {s[0]+y, s[1]+y*y, s[2]+y*y*y};
}

I key(Sums s, int sign) {
    return (mod(sign*s[0],step)*square + mod(sign*s[1],square))*cube
           + mod(sign*s[2],cube);
}

std::array<std::vector<int>,11> prime_positions() {
    std::array<std::vector<int>,11> groups;
    const int bound = int(std::sqrt(91*square));
    assert(bound*bound <= 91*square && (bound+1)*(bound+1) > 91*square);
    for (int y = -bound; y <= bound; ++y) {
        if (y % step == 0 && std::abs(y) <= 6*step) continue;
        const int value = center + unit*y;
        if (prime(value)) groups[mod(y,11)].push_back(y);
    }
    return groups;
}

struct Partial {
    std::array<int,3> values;
    Sums sums;
};

struct Search {
    int n;
    const std::array<std::vector<int>,11> &groups;
    std::map<Sums, std::vector<Points>> original;
    std::unordered_multimap<I, Partial> left;
    Points residues{}, chosen{};
    I patterns = 0, partials = 0, joined = 0, hits = 0;

    Search(int size, const std::array<std::vector<int>,11> &classes)
        : n(size), groups(classes) {
        for (int mask = 0; mask < (1 << 13); ++mask) {
            if (__builtin_popcount(mask) != n) continue;
            Points rows{};
            Sums sums{};
            int used = 0;
            for (int r = 1; r <= 13; ++r) {
                if (mask & (1 << (r-1))) {
                    sums = add(sums, (r-7)*step);
                    rows[used++] = r;
                }
            }
            original[sums].push_back(rows);
        }
    }

    void join(Sums s) {
        const int cut = n/2;
        auto range = left.equal_range(key(s,-1));
        for (auto it = range.first; it != range.second; ++it) {
            const Partial &part = it->second;
            if (residues[cut] == residues[cut-1] && chosen[cut] <= part.values[cut-1])
                continue;
            ++joined;
            Sums total{};
            for (int i = 0; i < 3; ++i) total[i] = s[i]+part.sums[i];
            auto match = original.find(total);
            if (match == original.end()) continue;
            Points points = chosen;
            std::copy_n(part.values.begin(),cut,points.begin());
            std::sort(points.begin(),points.begin()+n);
            assert(std::adjacent_find(points.begin(),points.begin()+n) == points.begin()+n);
            for (const Points &rows : match->second) {
                for (int j = 0; j < n; ++j) std::cout << rows[j] << ' ';
                for (int j = 0; j < n; ++j)
                    std::cout << center+unit*points[j] << (j+1 == n ? '\n' : ' ');
                ++hits;
            }
        }
    }

    // Choose in residue order, breaking ties by the actual integer.
    // The order constraint across the cut is applied at the join.
    void halves(int start, int end, int pos, Sums sums) {
        if (pos == end) {
            ++partials;
            if (start) {
                join(sums);
            } else {
                Partial part{{},sums};
                std::copy_n(chosen.begin(),end,part.values.begin());
                left.emplace(key(sums,1),part);
            }
            return;
        }
        for (int y : groups[residues[pos]]) {
            if (pos > start && residues[pos] == residues[pos-1] && y <= chosen[pos-1])
                continue;
            Sums next = add(sums,y);
            if (next[1] > 182*square) continue;
            chosen[pos] = y;
            halves(start,end,pos+1,next);
        }
    }

    void patterns_at_11(int pos, int lower, Sums sums) {
        if (pos == n) {
            for (I s : sums) if (s % 11) return;
            ++patterns;
            left.clear();
            halves(0,n/2,0,{});
            if (!left.empty()) halves(n/2,n,n/2,{});
            return;
        }
        for (int r = lower; r < 11; ++r) {
            if ((center+unit*r) % 11 == 0) continue;
            residues[pos] = r;
            patterns_at_11(pos+1,r,add(sums,r));
        }
    }
};
} // namespace

int main() {
    const auto groups = prime_positions();
    int count = 0;
    for (const auto &group : groups) count += int(group.size());
    std::cerr << "Positions " << count << "\nn patterns partials joins hits\n";
    for (int n = 4; n <= 7; ++n) {
        Search search(n,groups);
        search.patterns_at_11(0,0,{});
        std::cerr << n << ' ' << search.patterns << ' ' << search.partials << ' '
                  << search.joined << ' ' << search.hits << '\n';
    }
}
