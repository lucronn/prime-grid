// Complete four-moment candidates having a heavily occupied column.
// Input and the two independent witnesses are documented in prime_thirteen_columns.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

#ifdef NDEBUG
#error Enable integer and search assertions
#endif

using I = std::int64_t;
using Points = std::vector<int>;
using Four = std::array<I,4>;
using Small = std::array<int,4>;
using Wide = __int128;

int mod(I x, int p) {
    int r = int(x % p);
    return r < 0 ? r+p : r;
}

Four powers(I x) {
    return {x, x*x, x*x*x, x*x*x*x};
}

Four operator+(Four a, const Four& b) {
    for (int j=0; j<4; ++j) a[j] += b[j];
    return a;
}

Four operator-(Four a, const Four& b) {
    for (int j=0; j<4; ++j) a[j] -= b[j];
    return a;
}

// Sum of outer products of (1,x,x²) for the positions still to choose.
bool possible(int count, const Four& s) {
    auto [a,b,c,d] = s;
    if (count*b < a*a || d<0 || count*d < b*b) return false;
    return Wide(count*b-a*a)*d + (2*Wide(a)*c-Wide(b)*b)*b >= Wide(count)*c*c;
}

struct Piece {
    Four sum{};
    Small items{};
};

template<class Emit>
void select(const Points& values, int n, const Emit& emit) {
    assert(n >= 0 && n <= 4);
    Piece part;
    auto choose = [&](auto& self, int start, int k, Four sum) -> void {
        if (k == n) {
            part.sum = sum;
            emit(part);
            return;
        }
        for (int i=start; i+n-k <= int(values.size()); ++i) {
            part.items[k] = values[i];
            self(self,i+1,k+1,sum+powers(values[i]));
        }
    };
    choose(choose,0,0,{});
}

// Among the on-column coordinates, index the four largest by exact
// moments. A separate occupancy bitset avoids most random record reads.
struct LastFour {
    static constexpr unsigned size = 1U << 20;
    struct Entry { Piece piece; int next; };
    std::vector<int> heads = std::vector<int>(size,-1);
    std::vector<Entry> data;
    std::vector<std::uint64_t> used = std::vector<std::uint64_t>(size);
    std::vector<Piece> prefix;
    int length;

    static std::uint32_t hash(const Four& m) {
        auto [a,b,c,d] = m;
        const std::uint64_t mix = a*0x403d64a1ULL + b*0xd831d10bULL +
                                  c*0x70143df1ULL + d*0x5ab04147ULL;
        return std::uint32_t(mix ^ (mix >> 31));
    }

    LastFour(const Points& column, int n) : length(n-4) {
        const size_t k = column.size();
        assert(k >= 4);
        data.reserve(k*(k-1)*(k-2)*(k-3)/24);
        select(column,4,[&](const Piece& block) {
            unsigned key = hash(block.sum);
            unsigned bucket = key % size;
            used[bucket] |= 1ULL << ((key>>20)&63);
            data.push_back({block, heads[bucket]});
            heads[bucket] = int(data.size())-1;
        });
        select(column,length,[&](const Piece& block) { prefix.push_back(block); });
    }

    template<class Emit>
    void complete(const Four& target, const Emit& emit) const {
        for (const Piece& first : prefix) {
            auto need = target-first.sum;
            if (need[1]<0 || need[3]<0) continue;
            unsigned key = hash(need);
            unsigned bucket = key % size;
            if (!(used[bucket] & (1ULL << ((key>>20)&63)))) continue;
            for (int j=heads[bucket]; j>=0; j=data[j].next) {
                const Piece& tail = data[j].piece;
                if (tail.sum != need || (length && first.items[length-1] >= tail.items[0])) continue;
                Points answer(first.items.begin(),first.items.begin()+length);
                answer.insert(answer.end(),tail.items.begin(),tail.items.end());
                emit(answer);
            }
        }
    }
};

using Options = std::vector<Piece>;

// Treat equal residues as a unit. Store no more than four points per side.
struct Side {
    std::vector<const Options*> groups;
    int n = 0;

    template<class Emit>
    void enumerate(const Emit& emit) const {
        Piece block;
        auto next = [&](auto& self, size_t i, int start, Four sum) -> void {
            if (i == groups.size()) {
                assert(n == start);
                block.sum = sum;
                emit(block);
                return;
            }
            for (const auto& option : *groups[i]) {
                int end = start;
                for (int v : option.items) {
                    if (!v) break; // Off-column translated coordinates are nonzero.
                    assert(end < n);
                    block.items[end++] = v;
                }
                self(self,i+1,end,sum+option.sum);
            }
        };
        next(next,0,0,{});
    }
};

struct Stats {
    I visits=0, hits=0, viable=0, filled=0;
};

void run(int p, int column, const Points& primes, std::array<int,13> counts) {
    int height = counts[column];
    assert(height >= 5 && height <= 8);
    std::array<Points,13> by;
    for (int y : primes) by[mod(y,p)].push_back(y-column);
    Points on;
    for (int y : by[column]) on.push_back(y/p);
    LastFour inside(on,height);
    std::vector<Options> groups;
    Points lengths;
    for (int r=0; r<p; ++r) {
        if (!counts[r] || r==column) continue;
        groups.emplace_back();
        lengths.push_back(counts[r]);
        select(by[r],counts[r],[&](const Piece& v) { groups.back().push_back(v); });
        assert(!groups.back().empty());
    }
    // Minimize visits subject to the four-position memory cap.
    Side left, right;
    I best = INT64_MAX;
    for (size_t mask=1; mask<(1ULL<<groups.size()); ++mask) {
        Side a,b;
        I u=1, v=1;
        for (size_t j=0; j<groups.size(); ++j) {
            bool take = (mask>>j)&1;
            auto& side = take ? a : b;
            side.n += lengths[j];
            side.groups.push_back(&groups[j]);
            (take ? u : v) *= I(groups[j].size());
        }
        if (std::max(a.n,b.n)>4 || u>v || u+v>=best) continue;
        best = u+v;
        left = a;
        right = b;
    }
    assert(left.n+right.n==13-height && best<INT64_MAX);

    Four target{}, scale=powers(p);
    for (int i=-6; i<=6; ++i) target = target+powers(143*i-column);
    // Low base-p digits are fixed by the chosen sets of residue classes.
    // Match the remaining six digits across powers two to four.
    auto key = [&](const Four& s) {
        return mod(s[1],p*p)/p + p*(mod(s[2],p*p*p)/p + p*p*(mod(s[3],p*p*p*p)/p));
    };
    struct Link { Small items; int next; };
    std::vector<int> head(p*p*p*p*p*p,-1);
    std::vector<Link> links;
    I leftsize=1;
    for (auto group : left.groups) leftsize *= I(group->size());
    links.reserve(leftsize);
    Stats stats;
    left.enumerate([&](const Piece& piece) {
        ++stats.visits;
        int& slot = head[key(piece.sum)];
        links.push_back({piece.items,slot});
        slot = int(links.size())-1;
    });
    right.enumerate([&](const Piece& part) {
        ++stats.visits;
        Four residual = target-part.sum;
        for (int i=head[key(residual)]; i>=0; i=links[i].next) {
            ++stats.hits;
            const Small& first = links[i].items;
            Four missing = residual;
            for (int j=0; j<left.n; ++j) missing = missing-powers(first[j]);
            for (int j=0; j<4; ++j) {
                assert(missing[j]%scale[j]==0);
                missing[j] /= scale[j];
            }
            if (!possible(height,missing)) continue;
            ++stats.viable;
            inside.complete(missing,[&](Points result) {
                ++stats.filled;
                for (int& y : result) y = p*y+column;
                for (int j=0; j<left.n; ++j) result.push_back(first[j]+column);
                for (int j=0; j<right.n; ++j) result.push_back(part.items[j]+column);
                std::sort(result.begin(),result.end());
                std::cout << "solution";
                for (int y : result) std::cout << ' ' << y;
                std::cout << '\n';
            });
        }
    });
    assert(stats.visits==best);
    std::cout << p << ' ' << column << ' ' << height << ' ' << stats.visits << ' '
              << stats.hits << ' ' << stats.viable << ' ' << stats.filled << std::endl;
}

int main() {
    int n,p,column;
    if (!(std::cin >> n)) return 1;
    Points primes(n);
    for (auto& y : primes) std::cin >> y;
    assert(std::is_sorted(primes.begin(),primes.end()));
    while (std::cin >> p >> column) {
        assert(p==11 || p==13);
        std::array<int,13> counts{};
        for (int r=0; r<p; ++r) std::cin >> counts[r];
        assert(std::cin);
        run(p,column,primes,counts);
    }
}
