// Verify the lower bound using the packed output of prime_thirteen_clues_check.py.
// The original lower bound makes binary decisions on individual clues.
// With --reach, enumerate the longer prefix by branching on unmet rivals.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error Keep arithmetic and search checks enabled.
#endif

using Word = std::uint64_t;
constexpr int rows = 12;
constexpr int supports = 1 << rows;
constexpr int full = supports - 1;
constexpr int offset[] = {0, 5, 9, 14, 21, 26, 32, 37, 44, 48, 53, 57, 63};
constexpr Word bit(int k) { return Word(1) << k; }
constexpr Word row(int i) { return bit(offset[i+1]) - bit(offset[i]); }
int size_of(Word mask) { return __builtin_popcountll(mask); }

int footprint(Word mask) {
    int result = 0;
    for (int i = 0; i < rows; ++i)
        if (mask & row(i)) result |= 1 << i;
    return result;
}

struct Record {
    Word start, low, high;
};
static_assert(sizeof(Record) == 3*sizeof(Word));

std::vector<Record> read_records(const char* file, bool reach) {
    std::ifstream input(file, std::ios::binary);
    std::vector<Record> records(reach ? 1004355 : 803911);
    const Word last_start = reach ? 670239726 : 536477785;
    assert(input.read(reinterpret_cast<char*>(records.data()), records.size()*sizeof(Record)));
    assert(input.peek() == std::ifstream::traits_type::eof());
    Word previous = 0;
    for (auto r : records) {
        assert(previous < r.start && r.start <= last_start && r.start != 14933623);
        assert(r.low < bit(63) && r.high < 8 && (r.low | r.high));
        previous = r.start;
    }
    // Shorter clauses first, to encounter likely obstructions early.
    std::sort(records.begin(), records.end(), [](Record a, Record b) {
        return size_of(a.low) < size_of(b.low);
    });
    return records;
}

struct Clause {
    Word bits;
    int involved;
};

struct Decision {
    Word clue;
    int later_rows;
    std::vector<Word> closing;
    unsigned hot;

    bool may_skip(Word selected) {
        for (std::size_t j = 0; j < closing.size(); ++j) {
            if (!(closing[j] & selected)) {
                // Cache a few recent obstructions. This permutes the list only.
                if (j >= 8) {
                    std::swap(closing[j], closing[hot]);
                    hot = (hot+1) % 8;
                }
                return false;
            }
        }
        return true;
    }
};

using Counts = std::array<int, supports>;

struct Search {
    std::array<Decision, 63> decisions;
    int length;
    Word solution = 0;
    Word visits = 0;

    bool choose(int level, Word selected, int budget) {
        while (level < length) {
            auto& decision = decisions[level++];
            ++visits;
            // Every later active row still requires at least one distinct clue.
            if (budget > decision.later_rows &&
                choose(level, selected | decision.clue, budget-1)) return true;
            if (!decision.may_skip(selected)) return false;
        }
        solution = selected;
        return true;
    }

    // Static ordering for a given support. Favor narrow rows and rows that
    // make many clauses decidable. Ordering has no bearing on completeness.
    static int next_row(int pending, Word allowed, const Counts& counts) {
        int best = -1;
        double score = -1;
        for (int i = 0; i < rows; ++i) {
            if (!(pending & (1 << i))) continue;
            int width = size_of(row(i) & allowed);
            int newly = counts[(full ^ pending) | (1 << i)] - counts[full ^ pending];
            double value = double(1+newly)/(width*width*width);
            if (value > score) {
                score = value;
                best = i;
            }
        }
        return best;
    }

    bool solve(const std::vector<Clause>& rivals, const Counts& counts,
               Word allowed, int budget) {
        int pending = footprint(allowed);
        if (size_of(pending) > budget || counts[full ^ pending]) return false;
        std::array<Word, supports> last_row{};
        int level_of[63];
        length = 0;
        while (pending) {
            int i = next_row(pending, allowed, counts);
            pending ^= 1 << i;
            Word active = row(i) & allowed;
            for (int s = 1; s < supports; ++s)
                if (s & (1 << i)) last_row[s] = active;
            for (Word bits = active; bits; bits &= bits-1) {
                int k = __builtin_ctzll(bits);
                level_of[k] = length;
                auto& step = decisions[length++];
                step.clue = bit(k);
                step.later_rows = size_of(pending);
                step.closing.clear();
                step.hot = 0;
            }
            // A synthetic clause enforces at least one selection in this row.
            decisions[length-1].closing.push_back(active);
        }
        for (const auto& rival : rivals) {
            Word bits = rival.bits & last_row[rival.involved];
            // The positive control restricts the available cells within each
            // row as well. Its last usable row can therefore move earlier.
            if (!bits) bits = rival.bits & last_row[footprint(rival.bits & allowed)];
            assert(bits);
            int last = 63 - __builtin_clzll(bits);
            decisions[level_of[last]].closing.push_back(rival.bits);
        }
        return choose(0, 0, budget);
    }
};

struct Instance {
    Word forced = 0;
    std::vector<Clause> rivals;
    Counts counts{};

    Instance(const std::vector<Record>& records, Word tail) {
        for (auto r : records)
            if (!(r.high & tail) && size_of(r.low) == 1) forced |= r.low;
        for (auto r : records) {
            if ((r.high & tail) || (r.low & forced)) continue;
            int positions = footprint(r.low);
            rivals.push_back({r.low, positions});
            ++counts[positions];
        }
        // counts[S] is the number of unhit rivals whose possible rows lie
        // entirely inside S. Omitting S is feasible only when this is zero.
        for (int i = 0; i < rows; ++i)
            for (int s = 0; s < supports; ++s)
                if (s & (1 << i)) counts[s] += counts[s ^ (1 << i)];
    }
};

struct Stage {
    Word columns;
    std::vector<Word> closing;
    int reserve;

    // Each clause confined to this row must be hit here regardless of the
    // earlier choices. The row itself is always one of these clauses.
    int minimum() const {
        Word common = columns;
        std::vector<Word> local;
        for (Word clause : closing) {
            if (clause & ~columns) continue;
            common &= clause;
            local.push_back(clause);
        }
        if (common) return 1;
        int best = size_of(columns);
        for (Word subset = columns; subset && best > 2; subset = (subset-1) & columns) {
            if (size_of(subset) >= best) continue;
            if (std::all_of(local.begin(), local.end(),
                            [subset](Word clause) { return subset & clause; }))
                best = size_of(subset);
        }
        return best;
    }
};

struct Reach {
    std::array<Stage, rows> stages;
    int length;
    Word mandatory, tail;
    Word visits = 0;
    std::vector<std::pair<Word, Word>> lists;

    void advance(int pos, Word selected, int budget) {
        if (pos == length) {
            Word low = selected | mandatory;
            assert(!budget && size_of(low) + size_of(tail) == 18);
            lists.emplace_back(low, tail);
            return;
        }
        const auto& stage = stages[pos];
        choose(pos, selected, stage.columns, budget-stage.reserve, 0);
    }

    // Every clause before 'from' is already hit. Only permute the suffix,
    // so sibling branches can rely on the same settled prefix.
    void choose(int pos, Word selected, Word free, int slots, std::size_t from) {
        ++visits;
        auto& stage = stages[pos];
        auto& clauses = stage.closing;
        if (slots == 1) {
            // With one slot, the next clue must hit *every* unmet rival.
            Word possible = free;
            bool required = false;
            for (std::size_t j = from; j < clauses.size(); ++j) {
                if (clauses[j] & selected) continue;
                required = true;
                possible &= clauses[j];
                if (!possible) {
                    std::swap(clauses[from], clauses[j]);
                    return;
                }
            }
            if (!required) advance(pos+1, selected, stage.reserve+1);
            for (; possible; possible &= possible-1)
                advance(pos+1, selected | (possible & -possible), stage.reserve);
            return;
        }
        for (std::size_t j = from; j < clauses.size(); ++j) {
            if (clauses[j] & selected) continue;
            // Partition by the least chosen bit of this unmet clause.
            // Later branches exclude every earlier candidate for that bit.
            Word candidates = free & clauses[j];
            std::swap(clauses[from], clauses[j]);
            while (candidates) {
                Word clue = candidates & -candidates;
                candidates ^= clue;
                free ^= clue;
                choose(pos, selected | clue, free, slots-1, j+1);
            }
            return;
        }
        // All closing clauses are settled. Extras here can still be needed
        // for rivals that close later. Enumerate them in increasing order.
        advance(pos+1, selected, stage.reserve+slots);
        while (free) {
            Word clue = free & -free;
            free ^= clue;
            choose(pos, selected | clue, free, slots-1, clauses.size());
        }
    }

    void solve(const Instance& problem, Word allowed, Word high, int budget) {
        mandatory = problem.forced;
        tail = high;
        int pending = footprint(allowed);
        std::array<int, supports> last{};
        length = 0;
        while (pending) {
            int i = Search::next_row(pending, allowed, problem.counts);
            pending ^= 1 << i;
            auto& stage = stages[length];
            stage.columns = row(i) & allowed;
            stage.closing.clear();
            for (int s = 1; s < supports; ++s)
                if (s & (1 << i)) last[s] = length;
            ++length;
        }
        for (auto rival : problem.rivals) {
            auto& stage = stages[last[rival.involved]];
            assert(rival.bits & stage.columns);
            stage.closing.push_back(rival.bits & allowed);
        }
        int reserve = 0;
        for (int i = length-1; i >= 0; --i) {
            auto& stage = stages[i];
            stage.closing.push_back(stage.columns);
            stage.reserve = reserve;
            reserve += stage.minimum();
        }
        if (reserve <= budget) advance(0, 0, budget);
    }
};

void control(const std::vector<Record>& records) {
    Word low = 0, high = 0;
    for (int k : {8,65,31,12,62,17,41,35,0,23,56,47,50,51,32,64,4,18}) {
        if (k < 63) low |= bit(k);
        else high |= bit(k-63);
    }
    assert(size_of(low) + size_of(high) == 18);
    for (auto r : records) assert((r.high & high) || (r.low & low));
    Instance test(records, high);
    assert(!(test.forced & ~low));
    Search engine;
    assert(engine.solve(test.rivals, test.counts, low ^ test.forced,
                        size_of(low ^ test.forced)));
    assert((engine.solution | test.forced) == low);
    std::cout << "18-clue control passed on " << records.size() << " rivals\n";
}

int main(int argc, char** argv) {
    assert(argc == 2 || (argc == 3 && std::string(argv[2]) == "--reach"));
    const bool reach = argc == 3;
    const auto records = read_records(argv[1], reach);
    control(records);
    Search engine;
    Reach census;
    for (Word tail = 0; tail < 8; ++tail) {
        Instance problem(records, tail);
        int budget = (reach ? 18 : 17) - size_of(tail) - size_of(problem.forced);
        int trials = 0;
        const Word& visits = reach ? census.visits : engine.visits;
        Word before = visits;
        for (int active = 0; active < supports; ++active) {
            if (problem.counts[full ^ active] || size_of(active) > budget) continue;
            Word allowed = 0;
            for (int i = 0; i < rows; ++i)
                if (active & (1 << i)) allowed |= row(i);
            allowed &= ~problem.forced;
            if (footprint(allowed) != active) continue;
            ++trials;
            if (reach) {
                census.solve(problem, allowed, tail, budget);
                continue;
            }
            if (engine.solve(problem.rivals, problem.counts, allowed, budget)) {
                Word selected = engine.solution | problem.forced;
                for (auto r : records) assert((r.high & tail) || (r.low & selected));
                std::cerr << "Counterexample, low/high masks " << selected << ' ' << tail << '\n';
                return 1;
            }
        }
        std::cout << "Tail, supports searched, " << (reach ? "nodes " : "binary decisions ")
                  << tail << ' ' << trials << ' ' << visits-before << std::endl;
    }
    if (reach) {
        auto& lists = census.lists;
        std::sort(lists.begin(), lists.end());
        assert(!lists.empty() && std::adjacent_find(lists.begin(), lists.end()) == lists.end());
        for (auto [low, high] : lists)
            std::cout << "List " << low << ' ' << high << '\n';
        std::cout << "Total nodes " << census.visits << ", solutions " << lists.size() << '\n';
        return 0;
    }
    std::cout << "No set of at most 17 clues, total decisions " << engine.visits << '\n';
}
