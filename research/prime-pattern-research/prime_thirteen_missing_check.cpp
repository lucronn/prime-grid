// Count unlabeled induced tables with automorphism multiplicities.
// Independent of the original-to-target placement search.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

constexpr int n = 13;
using Key = std::array<std::uint64_t, 3>;
using Row = std::array<int, n>;
using Labels = std::array<std::uint64_t, n>;

struct Entry {
    Key key{};
    std::uint64_t orders = 0;
    int code = 0, mask = 0;
};

int pop(int& mask) {
    const int first = __builtin_ctz(mask);
    mask &= mask - 1;
    return first;
}

struct Graph {
    std::array<Row, n> edge{};
    std::array<Row, n> differences{};
    Row order{};
    Row twins{};
    Entry best;

    void read() {
        Row rows{};
        for (int& row : rows) std::cin >> row;
        assert(std::cin);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                edge[i][j] = ((rows[i] >> j & 1) << 1) | (rows[j] >> i & 1);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                if (edge[i][j] != edge[j][i]) differences[i][j] = 1 << i;
                for (int k = 0; k < n; ++k)
                    if (k != i && k != j && edge[i][k] != edge[j][k])
                        differences[i][j] |= 1 << k;
            }
    }

    void visit(int left, int depth, Labels labels, Key key, std::uint64_t multiplicity) {
        if (!left) {
            if (key < best.key) {
                best.key = key;
                best.orders = 0;
            }
            if (key == best.key) best.orders += multiplicity;
            return;
        }
        // Branch on the smallest degree signature, refined by each earlier name.
        int choices = 0;
        auto least = UINT64_MAX;
        for (int mask = left; mask;) {
            const int i = pop(mask);
            if (labels[i] < least) {
                least = labels[i];
                choices = 0;
            }
            if (labels[i] == least) choices |= 1 << i;
        }
        while (choices) {
            const int i = __builtin_ctz(choices);
            const int copies = __builtin_popcount(choices & twins[i]);
            choices &= ~twins[i];
            const int remain = left ^ (1 << i);
            order[depth] = i;
            Key next = key;
            for (int j = 0; j < depth; ++j) {
                const int offset = depth*(depth-1) + 2*j;
                next[offset/64] |= std::uint64_t(edge[i][order[j]]) << (offset%64);
            }
            Labels updated = labels;
            for (int mask = remain; mask;) {
                const int j = pop(mask);
                updated[j] = 4*labels[j] + edge[j][i];
            }
            visit(remain, depth+1, updated, next, multiplicity*copies);
        }
    }

    Entry canonical(int code, int subset) {
        Labels labels{};
        for (int mask = subset; mask;) {
            const int i = pop(mask);
            twins[i] = 0;
            for (int other = subset; other;) {
                const int j = pop(other);
                labels[i] += 1 << (4*edge[i][j]);
                if (!(differences[i][j] & subset)) twins[i] |= 1 << j;
            }
        }
        best = Entry{};
        best.key.fill(UINT64_MAX);
        best.code = code;
        best.mask = subset;
        visit(subset, 0, labels, Key{}, 1);
        assert(best.orders > 0);
        return best;
    }
};

int main() {
    std::vector<Graph> graphs(512);
    for (auto& graph : graphs) graph.read();
    for (int size = 2; size <= n; ++size) {
        std::vector<int> subsets;
        for (int mask = 1; mask < (1 << n); ++mask)
            if (__builtin_popcount(mask) == size) subsets.push_back(mask);
        std::vector<Entry> index;
        index.reserve(graphs.size()*subsets.size());
        for (int code = 0; code < 512; ++code)
            for (int mask : subsets)
                index.push_back(graphs[code].canonical(code, mask));
        std::sort(index.begin(), index.end(), [](const Entry& a, const Entry& b) {
            return a.key < b.key;
        });
        std::array<int, 512> unique{};
        for (auto begin = index.begin(); begin != index.end();) {
            auto end = begin+1;
            while (end != index.end() && end->key == begin->key) {
                assert(end->orders == begin->orders);
                ++end;
            }
            const auto total = (end-begin)*begin->orders;
            assert(total % 2 == 0);
            for (auto it = begin; it != end; ++it) {
                if (total == 2) ++unique[it->code];
                if (it->code == 19)
                    std::cout << "subset " << it->mask << ' ' << total/2 << '\n';
            }
            begin = end;
        }
        std::cout << "size " << size;
        for (int count : unique) std::cout << ' ' << count;
        std::cout << '\n';
    }
}
