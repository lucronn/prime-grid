// Enumerate every hitting set of size at most budget for each allowed mask.
// Input: native uint64_t triples (start, low, high), then a separate text
// file of decimal queries (allowed_low, allowed_high, budget). Bit 63 of
// the full mask is bit 0 of high. The start is immaterial to this search.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using Word = std::uint64_t;
using Mask = __uint128_t;
constexpr Word low_bits = (Word(1) << 63) - 1;

Mask unpack(Word low, Word high) {
    if (low > low_bits || high > 7) throw std::runtime_error("invalid clue mask");
    return low | (Mask(high) << 63);
}

int weight(Mask bits) {
    return __builtin_popcountll(Word(bits)) + __builtin_popcountll(Word(bits >> 64));
}

std::vector<Mask> read_rivals(const char* path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("cannot open rivals");
    std::vector<Mask> rivals;
    Word record[3];
    while (input.read(reinterpret_cast<char*>(record), sizeof(record)))
        rivals.push_back(unpack(record[1], record[2]));
    if (!input.eof() || input.gcount()) throw std::runtime_error("incomplete rival record");
    return rivals;
}

struct Search {
    std::size_t index;
    std::vector<Mask> clauses;
    Word nodes = 0;
    Word lists = 0;

    void emit(Mask selected) {
        ++lists;
        std::cout << "List " << index << ' ' << (Word(selected) & low_bits)
                  << ' ' << Word(selected >> 63) << '\n';
    }

    // All clauses are hit. Include the current selection and every allowed
    // extension in increasing bit order, including nonminimal solutions.
    void extend(Mask selected, Mask available, int slots) {
        emit(selected);
        if (!slots) return;
        while (available) {
            Mask bit = available & -available;
            available ^= bit;
            extend(selected | bit, available, slots-1);
        }
    }

    // Clauses before 'from' are already hit. Reordering the suffix is safe
    // even across siblings since the caller only relies on that prefix.
    void visit(std::size_t from, Mask selected, Mask available, int slots) {
        ++nodes;
        std::size_t first = from;
        while (first < clauses.size() && (selected & clauses[first])) ++first;
        if (first == clauses.size()) {
            extend(selected, available, slots);
            return;
        }

        Mask choices = clauses[first] & available;
        if (!slots || !choices) {
            std::swap(clauses[from], clauses[first]);
            return;
        }
        if (slots == 1) {
            // One remaining clue must belong to every unmet clause.
            std::swap(clauses[from], clauses[first]);
            for (std::size_t j = first+1; choices && j < clauses.size(); ++j) {
                if (selected & clauses[j]) continue;
                choices &= clauses[j];
                if (!choices) std::swap(clauses[from+1], clauses[j]);
            }
            for (; choices; choices &= choices-1) emit(selected | (choices & -choices));
            return;
        }

        // A short lookahead selects a narrow branch and bounds the cost by
        // packing pairwise disjoint unmet clauses. All later clauses still
        // have to pass, even when the lookahead misses a better bound.
        Mask packed = choices;
        int needed = 1;
        int width = weight(choices);
        std::size_t pivot = first;
        const auto stop = std::min(first+48, clauses.size());
        for (std::size_t j = first+1; j < stop; ++j) {
            if (selected & clauses[j]) continue;
            Mask remaining = available & clauses[j];
            if (!remaining) {
                std::swap(clauses[from], clauses[j]);
                return;
            }
            if (!(packed & remaining)) {
                if (++needed > slots) return;
                packed |= remaining;
            }
            int count = weight(remaining);
            if (count < width) {
                width = count;
                pivot = j;
                choices = remaining;
            }
        }
        // With no surplus slot, every pick must hit a packed clause.
        if (needed == slots) {
            available &= packed;
            choices &= packed;
        }
        // Leave all other unmet clauses beyond 'first'. Keep the pivot at
        // the front of this suffix so siblings can find it quickly.
        std::swap(clauses[first], clauses[pivot]);
        std::swap(clauses[from], clauses[first]);
        // Partition by the least chosen bit of this clause. Later siblings
        // forbid all preceding choices, so no set is counted twice.
        while (choices) {
            Mask bit = choices & -choices;
            choices ^= bit;
            available ^= bit;
            visit(first+1, selected | bit, available, slots-1);
        }
    }

    void solve(const std::vector<Mask>& rivals, Mask allowed, int budget) {
        Mask forced = 0;
        for (Mask rival : rivals) {
            Mask options = rival & allowed;
            if (!options) return;
            if (!(options & (options-1))) forced |= options;
        }
        int left = budget - weight(forced);
        if (left < 0) return;
        std::array<std::vector<Mask>, 67> by_size;
        for (Mask rival : rivals) {
            if (rival & forced) continue;
            Mask options = rival & allowed;
            by_size[weight(options)].push_back(options);
        }
        for (auto& bucket : by_size)
            clauses.insert(clauses.end(), bucket.begin(), bucket.end());
        visit(0, forced, allowed ^ forced, left);
    }
};

int main(int argc, char** argv) try {
    if (argc != 3) throw std::runtime_error("usage: verify rivals queries");
    const auto rivals = read_rivals(argv[1]);
    std::ifstream queries(argv[2]);
    if (!queries) throw std::runtime_error("cannot open queries");
    std::size_t index = 0;
    while (queries >> std::ws && !queries.eof()) {
        Word low, high;
        int budget;
        if (!(queries >> low >> high >> budget) || budget < 0)
            throw std::runtime_error("invalid query");
        Search search{index, {}};
        search.solve(rivals, unpack(low, high), budget);
        std::cout << "Stats " << index << " nodes " << search.nodes
                  << " lists " << search.lists << std::endl;
        ++index;
    }
    if (queries.bad() || !std::cout) throw std::runtime_error("I/O failure");
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
