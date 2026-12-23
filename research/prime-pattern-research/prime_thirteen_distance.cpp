// Search over simultaneous permutations of the rows and columns.
// The input contains 512 verified square tables and the IDs to compare.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <numeric>

namespace {
constexpr int n = 13;
constexpr int full = (1 << n) - 1;
using Row = std::array<int,n>;
using Grid = std::array<Row,n>;

int bit(int i) { return 1 << i; }
int count(int mask) { return __builtin_popcount(mask); }
int first(int mask) { return __builtin_ctz(mask); }

struct Table {
    Row out{}, in{};
    Grid pair{};
    int asymmetric = 0;

    void read() {
        for (int i = 0; i < n; ++i) {
            std::cin >> out[i];
            assert(0 <= out[i] && out[i] <= full && !(out[i] & bit(i)));
            for (int j = 0; j < n; ++j)
                if (out[i] & bit(j)) in[j] |= bit(i);
        }
        for (int i = 0; i < n; ++i) {
            asymmetric += count(out[i] ^ in[i]);
            for (int j = 0; j < n; ++j)
                pair[i][j] = ((out[i] >> j) & 1) + 2*((in[i] >> j) & 1);
        }
        asymmetric /= 2;
    }
};

std::array<Table,512> tables;

struct Profile {
    int out, in, asymmetric;
    int lower(const Profile& p) const {
        return std::max(std::abs(out-p.out) + std::abs(in-p.in),
                        std::abs(asymmetric-p.asymmetric));
    }
};

Profile profile(const Table& t, int i, int mask) {
    return {count(t.out[i] & mask), count(t.in[i] & mask),
            count((t.out[i] ^ t.in[i]) & mask)};
}

struct Result {
    int distance = 157;
    int code = -1;
    Row order{};
    long long nodes = 0;

    void update(int cost, int candidate, const Row& mapping) {
        if (cost >= distance) return;
        bool forward = true, reverse = true;
        for (int i = 0; i < n; ++i) {
            forward &= mapping[i] == i;
            reverse &= mapping[i] == n-1-i;
        }
        if (forward || reverse) return;
        distance = cost;
        code = candidate;
        order = mapping;
    }
};

// Quick feasible rivals. 'mapping' sends a source name to its new position.
void seed(const Table& source, Result& best) {
    auto try_order = [&](const Row& mapping) {
        Row moved{};
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                if (source.out[i] & bit(j)) moved[mapping[i]] |= bit(mapping[j]);
        for (int c = 0; c < 512; ++c) {
            int cost = 0;
            for (int i = 0; i < n && cost < best.distance; ++i)
                cost += count(moved[i] ^ tables[c].out[i]);
            best.update(cost,c,mapping);
        }
    };
    Row mapping{};
    std::iota(mapping.begin(),mapping.end(),0);
    for (int i = 0; i < n; ++i)
        for (int j = i+1; j < n; ++j) {
            std::swap(mapping[i],mapping[j]);
            try_order(mapping);
            std::swap(mapping[i],mapping[j]);
        }
    // Other slopes are covered by reversing the new positions.
    for (int a = 1; a <= n/2; ++a)
        for (int b = 0; b < n; ++b) {
            for (int i = 0; i < n; ++i) mapping[i] = (a*i+b)%n;
            try_order(mapping);
        }
}

struct Match {
    const Table& source;
    const Table& target;
    int code;
    Result& best;
    Row image{};
    Grid crossing{};  // exact directed mismatches to already placed names

    void visit(int names, int slots, int used) {
        ++best.nodes;
        if (!names) {
            best.update(used,code,image);
            return;
        }
        // Errors have the parity of the difference in asymmetric pair counts.
        int budget = best.distance - 1 - used;
        if ((budget + used + source.asymmetric + target.asymmetric) % 2) --budget;
        if (budget < 0) return;
        std::array<Profile,n> right;
        for (int rest = slots; rest; rest &= rest-1) {
            int j = first(rest);
            right[j] = profile(target,j,slots);
        }

        // For each unused name, charge twice for edges to placed names
        // and once for each incident edge in the unplaced subtable. Thus
        // any bijection pays at least the sum of the row minima, in units
        // of half a directed flip. Also bound by the column minima.
        Grid cost;
        Row row_min, col_min;
        col_min.fill(100);
        int sum_rows = 0;
        for (int rest = names; rest; rest &= rest-1) {
            int i = first(rest);
            auto left = profile(source,i,names);
            int minimum = 100;
            for (int available = slots; available; available &= available-1) {
                int j = first(available);
                int value = 2*crossing[i][j] + left.lower(right[j]);
                cost[i][j] = value;
                minimum = std::min(minimum,value);
                col_min[j] = std::min(col_min[j],value);
            }
            row_min[i] = minimum;
            sum_rows += minimum;
            if (sum_rows > 2*budget) return;
        }
        int sum_cols = 0;
        for (int rest = slots; rest; rest &= rest-1) sum_cols += col_min[first(rest)];
        if (sum_cols > 2*budget) return;

        // Branch on the name with the fewest remaining possible positions.
        int chosen = -1, choices = 0, fewest = n+1, nearest = -1;
        for (int rest = names; rest; rest &= rest-1) {
            int i = first(rest), possible = 0, closest = -1;
            for (int available = slots; available; available &= available-1) {
                int j = first(available);
                if (sum_rows - row_min[i] + cost[i][j] > 2*budget ||
                    sum_cols - col_min[j] + cost[i][j] > 2*budget) continue;
                possible |= bit(j);
                if (closest < 0 || cost[i][j] < cost[i][closest]) closest = j;
            }
            if (!possible) return;
            if (count(possible) < fewest) {
                chosen = i;
                choices = possible;
                fewest = count(possible);
                nearest = closest;
            }
        }

        int remaining = names ^ bit(chosen);
        while (choices && used < best.distance) {
            int j = nearest >= 0 ? nearest : first(choices);
            nearest = -1;
            choices ^= bit(j);
            int free = slots ^ bit(j);
            image[chosen] = j;
            auto change = [&](int sign) {
                for (int rest = remaining; rest; rest &= rest-1) {
                    int i = first(rest);
                    for (int available = free; available; available &= available-1) {
                        int k = first(available);
                        int flips = count(source.pair[chosen][i] ^ target.pair[j][k]);
                        crossing[i][k] += sign * flips;
                    }
                }
            };
            change(1);
            visit(remaining,free,used+crossing[chosen][j]);
            change(-1);
        }
    }
};

void solve(int id) {
    const auto& source = tables[id];
    Result best;
    seed(source,best);
    int initial = best.distance;
    for (int c = 0; c < 512; ++c) {
        if (std::abs(source.asymmetric-tables[c].asymmetric) >= best.distance) continue;
        Match{source,tables[c],c,best}.visit(full,full,0);
    }
    std::cout << id << ' ' << initial << ' ' << best.distance << ' ' << best.code;
    for (int i : best.order) std::cout << ' ' << i;
    std::cout << ' ' << best.nodes << std::endl;
}
}

int main() {
    for (auto& table : tables) table.read();
    assert(std::cin);
    int id;
    while (std::cin >> id) {
        assert(id >= 0 && id < 512);
        solve(id);
    }
}
