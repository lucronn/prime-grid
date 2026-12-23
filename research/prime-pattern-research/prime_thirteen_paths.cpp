// One prime per row of prime_thirteen_disjoint.csv, using two different cuts.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>

#ifdef NDEBUG
#error Enable assertions
#endif

using Number = int64_t;
using Row = std::array<int,13>;
using Grid = std::array<Row,13>;
constexpr int mean = 15113803;

struct Choice {
    int code, sum;
    Number square;
};

template<class Visit>
void enumerate(const Grid& values, const Row& order, int first, int end, Visit visit) {
    auto walk = [&](auto& self, int depth, Choice path) -> void {
        if (depth == end) {
            visit(path);
            return;
        }
        const auto& row = values[order[depth]];
        for (int c = 0; c < 13; ++c) {
            Number y = row[c];
            self(self, depth+1, {path.code*13+c, path.sum+int(y), path.square+y*y});
        }
    };
    walk(walk, first, {});
}

struct Result {
    Number linear = 0;
    std::vector<Row> paths;
};

Result find_paths(Grid grid, bool alternating) {
    Row order{};
    int shift = alternating ? grid[0][0] : mean;
    int sum = 0;
    Number square = 0;
    for (int r = 0; r < 13; ++r) {
        order[r] = alternating ? (2*r+1)%13 : r;
        for (int& n : grid[r]) {
            assert((n-shift)%6 == 0);
            n = (n-shift)/6;
        }
        Number x = grid[r][0];
        sum += x;
        square += x*x;
    }
    constexpr unsigned mask = (1u << 23)-1;
    constexpr int zero = 8*60060;
    std::vector<int> hist(2*zero+1), heads(mask+1), prev(1);
    std::vector<Choice> items(1);
    prev.reserve(4826810);
    items.reserve(4826810);
    auto index = [alternating](int s, Number ss) {
        uint64_t u = uint64_t(ss)+(alternating ? 73244475u : 473917u)*uint64_t(s);
        return unsigned((u*11400714819323198485ull) >> 41);
    };
    enumerate(grid, order, 0, 6, [&](Choice v) {
        ++hist.at(zero+v.sum);
        int& head = heads[index(v.sum, v.square)];
        prev.push_back(head);
        head = int(items.size());
        items.push_back(v);
    });
    assert(items.size() == 4826810);
    Result result;
    enumerate(grid, order, 6, 13, [&](Choice v) {
        int need = sum-v.sum;
        Number want = square-v.square;
        result.linear += hist.at(zero+need);
        for (int k = heads[index(need, want)]; k; k = prev[k]) {
            const Choice& left = items[k];
            if (left.sum != need || left.square != want) continue;
            Row path{};
            int a = left.code, b = v.code;
            for (int r = 12; r >= 0; --r) {
                int& code = r < 6 ? a : b;
                path[order[r]] = code%13;
                code /= 13;
            }
            assert(!a && !b);
            result.paths.push_back(path);
        }
    });
    std::sort(result.paths.begin(), result.paths.end());
    assert(std::adjacent_find(result.paths.begin(),result.paths.end()) == result.paths.end());
    return result;
}

int main(int argc, char** argv) {
    assert(argc == 2);
    std::ifstream input(argv[1]);
    Grid board{};
    for (int r = 0; r < 13; ++r) {
        for (int c = 0; c < 13; ++c) {
            if (c) assert(input.get() == ',');
            input >> board[r][c];
            assert(std::abs(board[r][c]-(mean+(r-6)*30030)) < 15015);
        }
    }
    assert(input && (input >> std::ws).eof());
    auto reference = find_paths(board, false);
    auto alternate = find_paths(board, true);
    assert(reference.linear == alternate.linear && reference.paths == alternate.paths);
    std::cerr << "Both cuts: sum " << reference.linear << " squares " << reference.paths.size() << '\n';
    for (const auto& row : reference.paths) {
        for (int c : row) std::cout << char('A'+c);
        std::cout << '\n';
    }
}
