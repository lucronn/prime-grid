// Three or four exact power sums on a line of thirteen primes. See prime_thirteen_four.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#ifdef NDEBUG
#error Enable assertions
#endif

using Number = std::int64_t;
using Pattern = std::array<int, 13>;
using Moments = std::array<Number, 4>;
constexpr int buckets = 8192;
constexpr int max_period = 143;

struct Search {
    int degree, period, first_basis, second_basis, high_mod, low_mod;
    bool modular_fourth = false;
};

// Each basis is 1 modulo its own prime and 0 modulo the other.
constexpr Search fourth{4, 143, 78, 66, 143*143*143*143, 143*143*143};
constexpr Search fourth_remainder{4, 143, 78, 66, 143*143, 143*143*143, true};
constexpr Search third{3, 77, 22, 56, 77*77*77, 77*77};
constexpr Search third330{3, 91, 78, 14, 91*91*91, 91*91};
constexpr Search third210{3, 143, 78, 66, 143*143*143, 143*143};
Search search = fourth;

Moments powers(Number y) {
    return {y, y*y, y*y*y, search.degree == 4 ? y*y*y*y : 0};
}

void add(Moments& sums, int y) {
    auto term = powers(y);
    // In the shorter test the join already enforces the fourth remainder.
    const int exact = search.modular_fourth ? 3 : search.degree;
    for (int j = 0; j < exact; ++j) sums[j] += term[j];
}

// Every removed term is a multiple of the period. Its kth power
// vanishes modulo period^k. Join on the two highest powers, then
// compare all requested exact sums.
struct Key {
    int high, low;
};

int residue(Number x, int modulus) {
    int r = int(x % modulus);
    return r < 0 ? r+modulus : r;
}

Key fingerprint(int y) {
    auto p = powers(y);
    return {residue(p[search.degree-1], search.high_mod),
            residue(p[search.degree-2], search.low_mod)};
}

int fold(int sum, int modulus) {
    return sum >= modulus ? sum-modulus : sum;
}

Key combine(Key a, Key b) {
    return {fold(a.high+b.high, search.high_mod), fold(a.low+b.low, search.low_mod)};
}

struct Choice {
    Key key;
    std::vector<int> values;
};
using Block = std::vector<Choice>;

// Cache every nonempty subset of each nonzero residue class by size.
std::array<std::array<Block, 14>, max_period> options;
std::array<std::map<Moments, std::vector<Pattern>>, 14> kept_sets;

void prepare(const std::vector<int>& primes) {
    std::array<std::vector<int>, max_period> cells;
    for (int y : primes) cells[residue(y, search.period)].push_back(y);
    assert(cells[0].size() == 13);
    for (int r = 0; r < search.period; ++r) {
        const auto& cell = cells[r];
        assert(cell.size() <= 13);
        for (int mask = 0; mask < (1 << cell.size()); ++mask) {
            Choice take{};
            Moments removed{};
            Pattern kept{};
            int count = 0;
            for (int j = 0; j < int(cell.size()); ++j) {
                int y = cell[j];
                if (mask & (1 << j)) {
                    take.key = combine(take.key, fingerprint(y));
                    take.values.push_back(y);
                    kept[count++] = y;
                } else {
                    add(removed, y);
                }
            }
            if (r == 0) {
                assert(take.key.high == 0 && take.key.low == 0);
                kept_sets[count][removed].push_back(kept);
            } else if (count) {
                options[r][count].push_back(std::move(take));
            }
        }
    }
}

struct Side {
    std::array<const Block*, 13> groups{};
    int size = 0;
    Number volume = 1;

    void append(const Block& b) {
        groups[size++] = &b;
        volume *= b.size();
    }

    void decode(Number ordinal, Pattern& found, int& n) const {
        for (int j = size-1; j >= 0; --j) {
            const auto& block = *groups[j];
            for (int y : block[ordinal % block.size()].values) found[n++] = y;
            ordinal /= block.size();
        }
        assert(!ordinal);
    }

    template<class Visit>
    void enumerate(int i, Key key, const Visit& visit) const {
        if (i == size) {
            visit(key);
            return;
        }
        const auto& block = *groups[i];
        if (i == size-1) {
            for (const auto& c : block) visit(combine(key, c.key));
            return;
        }
        for (const auto& c : block) enumerate(i+1, combine(key, c.key), visit);
    }
};

struct Stats {
    Number layouts = 0, feasible = 0, visits = 0, hits = 0, solutions = 0;
};
std::array<Stats, 14> counts;

void verify(int kept, const Side& left, const Side& right, int i, Number j) {
    ++counts[kept].hits;
    Pattern values{};
    int n = 0;
    left.decode(i, values, n);
    right.decode(j, values, n);
    assert(n == 13-kept);
    Moments sums{};
    for (int k = 0; k < n; ++k) add(sums, values[k]);
    const auto& table = kept_sets[kept];
    auto matches = table.find(sums);
    if (matches == table.end()) return;
    for (const auto& fixed : matches->second) {
        Pattern result = values;
        std::copy_n(fixed.begin(), kept, result.begin()+n);
        std::sort(result.begin(), result.end());
        for (int y : result) std::cout << y << ' ';
        std::cout << '\n';
        ++counts[kept].solutions;
    }
}

struct Entry {
    Key key;
    int next;
};

int bucket(Key key) {
    return (std::uint32_t(key.high) + 11U*key.low) & (buckets-1);
}

void join(int kept, const Side& left, const Side& right) {
    static std::array<int, buckets> heads{};
    static std::vector<Entry> links;
    counts[kept].visits += left.volume+right.volume;
    // Index zero terminates each list. Retain every colliding partial choice.
    links.clear();
    links.push_back({});
    left.enumerate(0, {}, [&](Key key) {
        int& head = heads[bucket(key)];
        links.push_back({key, head});
        head = int(links.size())-1;
    });
    Number j = 0;
    right.enumerate(0, {}, [&](Key key) {
        Key need{fold(search.high_mod-key.high, search.high_mod),
                 fold(search.low_mod-key.low, search.low_mod)};
        for (int i = heads[bucket(need)]; i; i = links[i].next) {
            if (need.high == links[i].key.high && need.low == links[i].key.low)
                verify(kept, left, right, i-1, j);
        }
        ++j;
    });
    assert(Number(links.size()) == left.volume+1 && j == right.volume);
    for (const auto& e : links) heads[bucket(e.key)] = 0;
}

void solve(int kept, const Pattern& residues) {
    ++counts[kept].layouts;
    std::array<const Block*, 13> blocks{};
    int size = 0;
    for (int i = kept; i < 13;) {
        int end = i+1;
        while (end < 13 && residues[end] == residues[i]) ++end;
        const auto& block = options[residues[i]][end-i];
        if (block.empty()) return;
        blocks[size++] = &block;
        i = end;
    }
    ++counts[kept].feasible;
    std::sort(blocks.begin(), blocks.begin()+size,
              [](const Block* a, const Block* b) { return a->size() > b->size(); });
    Side left, right;
    for (int i = 0; i < size; ++i)
        (left.volume <= right.volume ? left : right).append(*blocks[i]);
    if (left.volume > right.volume) std::swap(left, right);
    join(kept, left, right);
}

// List all joint histograms by assigning the second coordinate in
// nondecreasing order inside each run of equal first coordinates.
struct Assignment {
    Pattern first, remaining{}, residues{};
    int kept;
    void assign(int index, int start) {
        if (index == 13) {
            solve(kept, residues);
            return;
        }
        int a = first[index];
        for (int b = start; b < 13; ++b) {
            if (remaining[b] == 0) continue;
            --remaining[b];
            residues[index] = (search.first_basis*a+search.second_basis*b)%search.period;
            bool repeat = index+1 < 13 && first[index+1] == a;
            assign(index+1, repeat ? b : 0);
            ++remaining[b];
        }
    }
};

std::vector<Pattern> read_patterns(int n) {
    std::vector<Pattern> result(n);
    for (auto& row : result) {
        for (int& i : row) std::cin >> i;
        assert(std::is_sorted(row.begin(), row.end()));
    }
    return result;
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--three") search = third;
    else if (argc == 2 && std::string(argv[1]) == "--remainder") search = fourth_remainder;
    else if (argc == 2 && std::string(argv[1]) == "--three-330") search = third330;
    else if (argc == 2 && std::string(argv[1]) == "--three-210") search = third210;
    else if (argc != 1) return 1;
    int minimum, n, row_count, col_count;
    if (!(std::cin >> minimum >> n >> row_count >> col_count)) return 1;
    assert(minimum >= 0 && minimum <= 13);
    int maximum = search.degree == 3 ? 3 : 13;
    assert(minimum <= maximum);
    std::vector<int> primes(n);
    for (int& y : primes) std::cin >> y;
    prepare(primes);
    auto first = read_patterns(row_count), second = read_patterns(col_count);
    assert(std::cin);
    for (const auto& a : first) {
        int zeros = int(std::count(a.begin(), a.end(), 0));
        for (const auto& b : second) {
            int more = int(std::count(b.begin(), b.end(), 0));
            int upper = std::min({zeros, more, maximum});
            for (int k = std::max(minimum, zeros+more-13); k <= upper; ++k) {
                Assignment pattern{a, {}, {}, k};
                for (int r : b) ++pattern.remaining.at(r);
                pattern.remaining[0] -= k;
                pattern.assign(k, k < zeros ? 1 : 0);
            }
        }
    }
    std::cerr << "Kept, layouts, feasible, visits, hash hits, exact solutions\n";
    for (int k = maximum; k >= minimum; --k) {
        const auto& c = counts[k];
        std::cerr << k << ' ' << c.layouts << ' ' << c.feasible << ' ' << c.visits
                  << ' ' << c.hits << ' ' << c.solutions << '\n';
    }
}
