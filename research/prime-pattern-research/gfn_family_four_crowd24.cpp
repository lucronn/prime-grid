// Compute row-major peer scores on the deduplicated 32/36-bit board.
#include "../eff-prime-search/quartet_pairs.h"

#include <algorithm>
#include <iostream>
#include <vector>

namespace {
using quartet_pairs::ScaledProduct;
using quartet_pairs::Word;
using quartet_pairs::Wide;
using quartet_pairs::bucket;
using quartet_pairs::buckets;
using quartet_pairs::require;

struct Counts {
    Word residue = 0;
    uint32_t initial = 0;
    uint32_t live = 0;
};
struct Scores {
    int64_t crowding = 0;
    int64_t peer_survival = 0;
};
static_assert(sizeof(Counts) == 16 && sizeof(Scores) == 16);

template<typename T>
void transfer_in(std::vector<T>& data) {
    std::cin.read(reinterpret_cast<char*>(data.data()), data.size() * sizeof(T));
    require(bool(std::cin), "truncated board input");
}

// Same scaled squaring as the independent fourth-power census.
Word power(Word base, int squares, const ScaledProduct& multiply) {
    const Word scale = (Wide(1) << 64) % multiply.q;
    Word value = multiply(base, Wide(scale) * scale % multiply.q);
    for (int j = 0; j < squares; ++j) value = multiply(value, value);
    return value;
}

void add_gate(const std::vector<Word>& x, const std::vector<Word>& y,
              const std::vector<uint8_t>& board, int64_t n, Word k,
              std::vector<Scores>& scores) {
    require(k >= 256 && k < 4096, "gate outside training interval");
    const Word q = 1 + (k << 24);
    const ScaledProduct multiply(q);
    const Word twist = power(2, 22, multiply);
    std::vector<Word> right(y.size());
    for (size_t j = 0; j < y.size(); ++j) {
        // Convert the right factor back to ordinary residues.
        right[j] = multiply(power(y[j], 23, multiply), 1);
    }

    std::array<Counts, buckets> table{};
    std::vector<uint16_t> slots;
    slots.reserve(scores.size());
    Word distinct = 0;
    for (size_t i = 0; i < x.size(); ++i) {
        const Word left = multiply(twist, power(x[i], 23, multiply));
        const auto* row = board.data() + i * y.size();
        for (size_t j = 0; j < y.size(); ++j) {
            if (!row[j]) continue;
            const Word key = multiply(left, right[j]);
            int slot = bucket(key);
            while (table[slot].residue && table[slot].residue != key) {
                slot = (slot + 1) % buckets;
            }
            auto& cell = table[slot];
            if (!cell.residue) {
                require(key && ++distinct <= 2 * k, "invalid class count");
                cell.residue = key;
            }
            ++cell.initial;
            if (row[j] == 2) {
                ++cell.live;
                slots.push_back(slot);
            }
        }
    }
    require(slots.size() == scores.size(), "live count mismatch");
    std::cout.write(reinterpret_cast<const char*>(&distinct), sizeof(distinct));
    for (const auto& cell : table) {
        if (!cell.initial) continue;
        require(cell.residue != q - 1 || cell.live == 0, "a hit survived");
        std::cout.write(reinterpret_cast<const char*>(&cell), sizeof(cell));
    }

    const int64_t weight = 2 * k;
    const int64_t other = scores.size() - 1;
    // Each absolute difference is at most n^2. Even 16 * 8192 * 2675^4
    // fits in a signed 64-bit integer.
    for (size_t i = 0; i < scores.size(); ++i) {
        const auto& cell = table[slots[i]];
        const int64_t initial = cell.initial - 1;
        const int64_t live = cell.live - 1;
        scores[i].crowding += weight * initial;
        scores[i].peer_survival += weight * (live * (n - 1) - initial * other);
    }
}
} // namespace

int main() try {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    std::vector<Word> dimensions(3);
    transfer_in(dimensions);
    auto rows = dimensions[0], cols = dimensions[1], gates = dimensions[2];
    require(rows && cols && rows <= 2675 && cols <= 2675 && gates == 16,
            "invalid dimensions");
    std::vector<Word> x(rows), y(cols), ks(gates);
    std::vector<uint8_t> board(rows * cols);
    transfer_in(x);
    transfer_in(y);
    transfer_in(ks);
    transfer_in(board);
    require(std::cin.peek() == EOF && *std::max_element(board.begin(), board.end()) <= 2,
            "invalid board");
    for (const auto& axis : {&x, &y}) {
        for (Word value : *axis) require(value && value < (Word(1) << 32), "bad axis");
    }
    const int64_t n = board.size() - std::count(board.begin(), board.end(), 0);
    std::vector<Scores> scores(std::count(board.begin(), board.end(), 2));
    require(!scores.empty(), "empty forecast");
    for (Word k : ks) add_gate(x, y, board, n, k, scores);
    std::cout.write(reinterpret_cast<const char*>(scores.data()), scores.size() * sizeof(Scores));
    std::cout.flush();
    require(bool(std::cout), "short output");
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
