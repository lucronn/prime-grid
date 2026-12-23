// Independent rank census. Build with C++17 and assertions enabled.
#include "prime_thirteen_ranks_sieve.hpp"
#include <algorithm>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

struct Window {
    int first, gap;
};

std::vector<Window> windows(const char *path, std::map<int, int>& ranks) {
    std::ifstream file(path);
    std::string line;
    std::getline(file, line);
    assert(line == "length,first,step,last" || line == "length,first,step,last\r");
    std::vector<Window> result;
    while (std::getline(file, line)) {
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream fields(line);
        int length, first, gap, last;
        fields >> length >> first >> gap >> last;
        assert(fields && length >= 13 && first >= 2 && gap > 0 && last <= limit);
        assert(first + (length - 1LL) * gap == last);
        for (int i = 0; i < length; ++i) ranks.emplace(first + i * gap, 0);
        for (int i = 0; i <= length - 13; ++i) result.push_back({first + i * gap, gap});
    }
    assert(file.eof() && result.size() == 596);
    return result;
}

struct Run {
    int length, first_rank, rank_step;
};

// Each residue retains the longest suffix with both spacings constant.
struct Suffix {
    int last = 0, rank = 0, length = 0, rank_step = 0;

    void finish(std::map<int, Run>& runs) const {
        if (length < 4) return;
        int first = last - (length - 1) * step;
        int first_rank = rank - (length - 1) * rank_step;
        auto inserted = runs.emplace(first, Run{length, first_rank, rank_step});
        assert(inserted.second && first_rank > 0 && rank_step > 0);
    }

    void visit(int prime, int index, std::map<int, Run>& runs) {
        bool adjacent = length && prime == last + step;
        int difference = adjacent ? index - rank : 0;
        if (adjacent && difference == rank_step) {
            ++length;
        } else {
            finish(runs);
            // When only the rank step changes, the shared endpoint starts a new pair.
            length = adjacent ? 2 : 1;
        }
        last = prime;
        rank = index;
        rank_step = difference;
    }
};

int main(int argc, char **argv) {
    std::map<int, int> ranks;
    const auto lines = windows(argc > 1 ? argv[1] : "prime_thirteen.csv", ranks);
    auto wanted = ranks.begin();
    std::map<int, Run> runs;
    std::vector<Suffix> suffix(step);
    int count = 0;
    auto visit = [&](int prime) {
        ++count;
        if (wanted != ranks.end()) {
            assert(wanted->first >= prime);  // A skipped requested value is composite.
            if (wanted->first == prime) {
                wanted->second = count;
                ++wanted;
            }
        }
        suffix[prime % step].visit(prime, count, runs);
    };

    visit_in_order(visit);
    assert(wanted == ranks.end());
    for (const auto& tail : suffix) tail.finish(runs);
    for (auto [first, gap] : lines) {
        std::cout << "W " << first << ' ' << gap;
        for (int i = 0; i < 13; ++i) std::cout << ' ' << ranks.at(first + i * gap);
        std::cout << '\n';
    }
    for (auto [first, run] : runs)
        std::cout << "R " << first << ' ' << run.length << ' ' << run.first_rank
                  << ' ' << run.rank_step << '\n';
    std::cout << "N " << count << '\n';
}
