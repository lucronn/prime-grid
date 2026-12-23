// Enumerate all lists up to a budget by selecting or skipping successive tests.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>

#ifdef NDEBUG
#error Assertions required
#endif

using Word = std::uint64_t;
using Mask = unsigned __int128;
struct Rival {
    Word start, low, high;
    Mask losses() const { return (Mask(high) << 63) | low; }
};
static_assert(sizeof(Rival) == 24);

int weight(Mask m) {
    return __builtin_popcountll(Word(m)) + __builtin_popcountll(Word(m >> 64));
}

struct Level {
    Mask bit;
    std::vector<Mask> closing;
    bool can_skip(Mask chosen) {
        for (auto& losses : closing) {
            if (!(losses & chosen)) {
                std::swap(losses, closing.front());
                return false;
            }
        }
        return true;
    }
};

struct Search {
    int index;
    Word visits = 0, solutions = 0;
    std::vector<Level> steps;
    explicit Search(int id) : index(id) {}

    // The shortest unassigned clauses guide the order, breaking ties by
    // how many new clauses become checkable at the proposed next bit.
    void order(std::vector<Mask>& pending, Mask available) {
        while (available) {
            std::array<Word, 66> scores{};
            for (Mask clause : pending) {
                Mask left = clause & available;
                assert(left);
                int size = weight(left);
                if (size > 9) continue;
                for (Mask bits = left; bits; bits &= bits-1) {
                    int i = Word(bits) ? __builtin_ctzll(Word(bits))
                                       : 64 + __builtin_ctzll(Word(bits >> 64));
                    scores[i] += Word(1) << (4*(9-size));
                }
            }
            int best = std::max_element(scores.begin(), scores.end()) - scores.begin();
            Mask bit = scores[best] ? Mask(1) << best : available & -available;
            available ^= bit;
            auto close = std::partition(pending.begin(), pending.end(),
                                        [available](Mask m) { return m & available; });
            steps.push_back({bit, {close, pending.end()}});
            pending.erase(close, pending.end());
        }
        assert(pending.empty());
    }

    void visit(std::size_t next, Mask chosen, int slots) {
        while (next < steps.size()) {
            auto& step = steps[next++];
            ++visits;
            if (slots) visit(next, chosen | step.bit, slots-1);
            if (!step.can_skip(chosen)) return;
        }
        ++solutions;
        std::cout << "List " << index << ' ' << Word(chosen & ((Mask(1) << 63)-1))
                  << ' ' << Word(chosen >> 63) << '\n';
    }

    void solve(const std::vector<Rival>& rivals, Mask allowed, int budget) {
        Mask forced = 0;
        for (auto& r : rivals) {
            Mask m = r.losses() & allowed;
            if (!m) return;
            if (!(m & (m-1))) forced |= m;
        }
        budget -= weight(forced);
        if (budget < 0) return;
        std::vector<Mask> pending;
        for (auto& r : rivals)
            if (!(r.losses() & forced)) pending.push_back(r.losses() & allowed);
        order(pending, allowed ^ forced);
        visit(0, forced, budget);
    }
};

int main(int argc, char** argv) {
    assert(argc == 3);
    std::ifstream data(argv[1], std::ios::binary);
    std::ifstream jobs(argv[2]);
    assert(data && jobs);
    std::vector<Rival> rivals;
    Rival r{};
    while (data.read(reinterpret_cast<char*>(&r), sizeof(r))) {
        assert(r.low >> 63 == 0 && r.high < 8);
        rivals.push_back(r);
    }
    assert(data.eof() && !data.gcount() && !rivals.empty());
    Word low, high;
    int index = 0, budget;
    while (jobs >> low >> high >> budget) {
        assert(low >> 63 == 0 && high < 8 && budget >= 0);
        Search s(index);
        s.solve(rivals, (Mask(high) << 63) | low, budget);
        std::cout << "Stats " << index << ' ' << s.visits << ' ' << s.solutions << std::endl;
        ++index;
    }
    assert(index && jobs.eof());
}
