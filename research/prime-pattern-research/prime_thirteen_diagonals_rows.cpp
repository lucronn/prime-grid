// Binary 13 x 13 reconstructions from both diagonal families and all row sums.
// Keep the odd checkerboard indexed by the row counts needed on the even one.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <unordered_map>
#include <vector>

#ifdef NDEBUG
#error Enable assertions for this census.
#endif

namespace {
using Count = std::uint64_t;
using Board = std::array<unsigned, 13>;
using Lines = std::array<int, 25>;

bool prime(int n) {
    for (int d = 2; d*d <= n; ++d)
        if (n % d == 0) return false;
    return n > 1;
}

struct Totals {
    Board rows{};
    Lines plus{}, minus{};

    explicit Totals(const Board& image) {
        for (int r = 0; r < 13; ++r) {
            for (int c = 0; c < 13; ++c) {
                if (image[r] & (1u << c)) {
                    ++rows[r];
                    ++plus[r+c];
                    ++minus[r+12-c];
                }
            }
        }
    }
};

// Each field stores at most four. Subtraction is used only when
// every component of the subtrahend is bounded by that of the minuend.
Count pack(const Board& rows) {
    Count result = 0;
    for (unsigned n : rows) {
        assert(n <= 4);
        result = (result << 3) + n;
    }
    return result;
}

template<int N> struct Matches {
    std::array<Count, N+1> histogram{};
    int minimum = N+1;
    Board example{};

    void save(int n, const Board& image) {
        if (n < minimum) {
            minimum = n;
            example = image;
        }
    }
};
using Index = std::unordered_map<Count, Matches<6>>;
using Result = Matches<13>;

struct Cell {
    int row, col, across, future;
};

struct Diagonal {
    int goal;
    std::vector<Cell> cells;
};

class Half {
    const Totals& target;
    const int color;
    std::vector<Diagonal> work;
    Lines remaining;
    Board used{}, image{};
    Count row_key;
    Index& index;
    Result& result;
    Count leaves = 0;

    void join(int center) {
        // This bound also keeps the product of the two leaf counts in uint64.
        ++leaves;
        assert(leaves < (Count(1) << 31));
        if (color == 1) {
            auto& odd = index[row_key - pack(used)];
            ++odd.histogram[center];
            odd.save(center, image);
            return;
        }
        auto found = index.find(pack(used));
        if (found == index.end()) return;
        const auto& odd = found->second;
        for (int n = 0; n <= 6; ++n)
            result.histogram[center+n] += odd.histogram[n];
        if (center + odd.minimum < result.minimum) {
            Board combined{};
            for (int r = 0; r < 13; ++r) combined[r] = image[r] | odd.example[r];
            result.save(center + odd.minimum, combined);
        }
    }

    void choose(std::size_t level, int center, int need, unsigned options, unsigned forced) {
        if (need < __builtin_popcount(forced) || need > __builtin_popcount(options)) return;
        if (!need) {
            visit(level+1, center);
            return;
        }
        const int i = __builtin_ctz(forced ? forced : options);
        const unsigned next = options ^ (1u << i);
        const Cell& cell = work[level].cells[i];
        --remaining[cell.across];
        ++used[cell.row];
        image[cell.row] |= 1u << cell.col;
        choose(level, center + (cell.col == 6), need-1, next, forced & next);
        image[cell.row] ^= 1u << cell.col;
        --used[cell.row];
        ++remaining[cell.across];
        if (!forced) choose(level, center, need, next, 0);
    }

    void visit(std::size_t level, int center) {
        if (level == work.size()) {
            join(center);
            return;
        }
        const Diagonal& line = work[level];
        unsigned options = 0, forced = 0;
        // An unfilled crossing diagonal with more marks needed than cells
        // left after this line has to take its unique intersection here.
        for (int i = 0; i < int(line.cells.size()); ++i) {
            const Cell& cell = line.cells[i];
            const int left = remaining[cell.across];
            if (left && used[cell.row] < target.rows[cell.row]) options |= 1u << i;
            if (left > cell.future) forced |= 1u << i;
        }
        if (!(forced & ~options)) choose(level, center, line.goal, options, forced);
    }

public:
    Half(const Totals& totals, int parity, Index& lookup, Result& answer)
        : target(totals), color(parity), remaining(totals.minus),
          row_key(pack(totals.rows)), index(lookup), result(answer) {}

    void run(unsigned columns) {
        // A cell at column c has diagonal indices r+c and r+12-c.
        // These always have the same parity.
        for (int d = color; d < 25; d += 2) {
            if (!target.plus[d]) continue;
            Diagonal line{target.plus[d], {}};
            for (int c = 0; c < 13; ++c) {
                int r = d-c;
                if (r < 0 || r > 12 || !(columns & (1u << c))) continue;
                int across = r+12-c;
                if (remaining[across]) line.cells.push_back({r, c, across, 0});
            }
            work.push_back(line);
        }
        std::stable_sort(work.begin(), work.end(), [](const Diagonal& a, const Diagonal& b) {
            return a.cells.size() < b.cells.size();
        });
        Lines capacity{};
        for (auto line = work.rbegin(); line != work.rend(); ++line)
            for (auto& cell : line->cells) cell.future = capacity[cell.across]++;
        for (int d = color; d < 25; d += 2)
            if (capacity[d] < remaining[d]) return;
        visit(0, 0);
    }
};

void census(const Totals& target, unsigned columns, Result& result) {
    Index index;
    Half(target, 1, index, result).run(columns);
    if (!index.empty()) Half(target, 0, index, result).run(columns);
}

void report(const char* name, const Totals& target, const Result& result) {
    const auto& h = result.histogram;
    std::cout << name << " total " << std::accumulate(h.begin(), h.end(), Count(0))
              << " histogram 0..13";
    for (Count count : h) std::cout << ' ' << count;
    std::cout << "\nminimum " << result.minimum << '\n';
    const Totals check(result.example);
    assert(check.rows == target.rows && check.plus == target.plus && check.minus == target.minus);
    int center = 0;
    for (unsigned row : result.example) {
        center += (row >> 6) & 1u;
        for (int c = 0; c < 13; ++c) std::cout << ((row >> c) & 1u ? 'X' : '.');
        std::cout << '\n';
    }
    assert(result.minimum == center && h[center]);
}
} // namespace

int main() {
    Board original{};
    for (int r = 0; r < 13; ++r)
        for (int c = 0; c < 13; ++c)
            if (prime(14'933'623 + 30'030*r + c-6)) original[r] |= 1u << c;
    const Totals target(original);
    Result any, even, three;
    census(target, 0x1fff, any);
    report("unrestricted", target, any);

    // The two top corners are forced by singleton diagonal counts.
    // As 6 divides the step, parity leaves only even c. Modulo 3 a
    // forbidden column class must be 1 or 2. Their two exclusions
    // are disjoint here: only three even columns are 0 modulo 3,
    // and four marks have to fit in the first row.
    assert(target.plus[0] == 1 && target.minus[0] == 1 && target.rows[0] == 4);
    census(target, 0x1555, even);
    report("mod 2", target, even);
    for (int excluded : {1, 2}) {
        unsigned columns = 0;
        for (int c = 0; c < 13; c += 2)
            if (c % 3 != excluded) columns |= 1u << c;
        census(target, columns, three);
    }
    report("mod 2 and 3", target, three);
}
