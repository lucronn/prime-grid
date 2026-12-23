// Count arrangements of a multiset of rows. The input has one bit per column.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>

#ifdef NDEBUG
#error Enable assertion checks
#endif

namespace {
using Order = std::array<int,13>;
using Scores = std::array<int,6>;
using Count = std::int64_t;
constexpr int height = 13;
constexpr int middle = height/2;

int overlap(int a, int b) {
    return __builtin_popcount(a & b);
}

int pairs(const Order& order, int lag) {
    int count = 0;
    for (int i = lag; i < height; ++i) count += overlap(order[i],order[i-lag]);
    return count;
}

// A permutation of the seven odd-numbered rows and one of the six even
// rows contribute separately to the scores at gaps of 2,4,...,12 rows.
Scores scores(const std::vector<int>& half) {
    Scores values{};
    for (int i = 0; i < int(half.size()); ++i)
        for (int j = 0; j < i; ++j) values[i-j-1] += overlap(half[i],half[j]);
    return values;
}

struct Join {
    Order target{};
    Count full = 0;

    explicit Join(const Order& original) {
        for (int k = 1; k < height; ++k) target[k] = pairs(original,k);
    }

    void check(const std::vector<int>& odd, const std::vector<int>& even) {
        Order candidate;
        for (int i = 0; i < height; ++i)
            candidate[i] = i%2 ? even[i/2] : odd[i/2];
        for (int lag = 11; lag > 0; lag -= 2)
            if (pairs(candidate, lag) != target[lag]) return;
        ++full;
        std::cout << "Order";
        for (int row : candidate) std::cout << ' ' << row;
        std::cout << '\n';
    }

    void visit(std::vector<int> odd, std::vector<int> even) {
        std::map<Scores,std::vector<std::vector<int>>> buckets;
        do {
            buckets[scores(even)].push_back(even);
        } while (std::next_permutation(even.begin(),even.end()));
        do {
            auto need = scores(odd);
            for (int j = 0; j < 6; ++j) need[j] = target[2*j+2]-need[j];
            auto found = buckets.find(need);
            if (found != buckets.end())
                for (const auto& other : found->second) check(odd,other);
        } while (std::next_permutation(odd.begin(),odd.end()));
    }

    void split(const Order& sorted, int position, std::vector<int>& odd, std::vector<int>& even) {
        if (position == height) {
            visit(odd,even);
            return;
        }
        int row = sorted[position], end = position+1;
        while (end < height && sorted[end] == row) ++end;
        int copies = end-position;
        for (int k = 0; k <= copies; ++k) {
            if (int(odd.size())+k > middle+1 || int(even.size())+copies-k > middle) continue;
            odd.insert(odd.end(),k,row);
            even.insert(even.end(),copies-k,row);
            split(sorted,end,odd,even);
            odd.resize(odd.size()-k);
            even.resize(even.size()-(copies-k));
        }
    }
};

constexpr int max_pairs = 34; // 35 marks, at least one occupied column
using Histogram = std::array<Count,max_pairs+1>;

struct Counts {
    std::vector<int> masks, copies, stride;
    int states = 1;
    std::vector<Histogram> table;

    explicit Counts(const Order& sorted) {
        for (int row : sorted) {
            if (masks.empty() || masks.back() != row) {
                masks.push_back(row);
                copies.push_back(0);
            }
            ++copies.back();
        }
        for (int n : copies) {
            stride.push_back(states);
            states *= n+1;
        }
        table.resize(states*masks.size());
    }

    // Append a row type exactly once per choice, even if several copies remain.
    Histogram distribution(const Order& allowed) {
        int types = masks.size();
        std::fill(table.begin(),table.end(),Histogram{});
        for (int j = 0; j < types; ++j)
            if (!(masks[j] & ~allowed[0])) table[stride[j]*types+j][0] = 1;
        std::vector<int> used(types);
        for (int state = 1; state < states-1; ++state) {
            int depth = 0;
            for (int j = 0; j < types; ++j) {
                used[j] = state/stride[j] % (copies[j]+1);
                depth += used[j];
            }
            for (int j = 0; j < types; ++j) {
                if (used[j] == copies[j] || (masks[j] & ~allowed[depth])) continue;
                auto& next = table[(state+stride[j])*types+j];
                for (int i = 0; i < types; ++i) {
                    if (!used[i]) continue;
                    const auto& previous = table[state*types+i];
                    int delta = overlap(masks[i],masks[j]);
                    for (int k = 0; k+delta <= max_pairs; ++k) next[k+delta] += previous[k];
                }
            }
        }
        Histogram result{};
        for (int i = 0; i < types; ++i)
            for (int k = 0; k <= max_pairs; ++k)
                result[k] += table[(states-1)*types+i][k];
        return result;
    }
};
} // namespace

int main() {
    Order input, sorted, allowed;
    int marks = 0;
    for (int& mask : input) {
        std::cin >> mask;
        assert(std::cin && mask > 0 && mask < (1 << height));
        marks += overlap(mask,mask);
    }
    assert(marks == 35);
    sorted = input;
    std::sort(sorted.begin(),sorted.end());
    Join search(input);
    std::vector<int> odd, even;
    search.split(sorted,0,odd,even);
    assert(search.full >= 2);
    Counts counts(sorted);
    int cutoff;
    while (std::cin >> cutoff) {
        for (int& mask : allowed) std::cin >> mask;
        assert(std::cin);
        auto histogram = counts.distribution(allowed);
        std::cout << "Counts " << cutoff;
        for (Count n : histogram) std::cout << ' ' << n;
        std::cout << '\n';
    }
}
