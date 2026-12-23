// Independent five-moment check after the 2,310-divisibility and |y| <= 85 bounds.
// Compile with C++17 and assertions enabled. No input files or assumed reflection.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <unordered_map>
#include <vector>

#ifdef NDEBUG
#error Enable assertions for this check
#endif

using Row = std::array<int, 13>;
using Half = std::array<int, 7>;
using Moments = std::array<int64_t, 5>;
constexpr int bound = 85;

int modulo(int64_t x, int modulus = 13) {
    const int residue = x % modulus;
    return residue < 0 ? residue + modulus : residue;
}

Moments moments(const Row& values) {
    Moments result{};
    for (int y : values) {
        int64_t power = 1;
        for (auto& entry : result) {
            power *= y;
            entry += power;
        }
    }
    return result;
}

int residue_key(const Row& values, int sign) {
    int key = 0;
    for (int64_t value : moments(values))
        key = 13*key + modulo(sign*value);
    return key;
}

template <class Emit>
void sorted_residues(Row& row, int index, int end, int minimum, const Emit& emit) {
    if (index == end) {
        emit(row);
        return;
    }
    for (int r = minimum; r < 13; ++r) {
        row[index] = r;
        sorted_residues(row, index+1, end, r, emit);
    }
}

bool permits_center(const Row& values) {
    std::array<bool, 13> used{};
    for (int y : values)
        used[modulo(y)] = true;
    return std::find(used.begin()+1, used.end(), false) != used.end();
}

std::vector<Row> patterns() {
    // Modulo 13 every desired moment vanishes. Split the sorted residues
    // exactly after slot six, even when a repeated class crosses the split.
    std::unordered_multimap<int, Row> table;
    Row six{}, seven{};
    sorted_residues(six, 0, 6, 0, [&](const Row& part) {
        table.emplace(residue_key(part, 1), part);
    });
    std::vector<Row> rows;
    sorted_residues(seven, 6, 13, 0, [&](const Row& part) {
        auto [it, end] = table.equal_range(residue_key(part, -1));
        for (; it != end; ++it) {
            if (it->second[5] > part[6])
                continue;
            Row row = part;
            std::copy_n(it->second.begin(), 6, row.begin());
            if (!permits_center(row))
                continue;
            // All y congruent to the same a != 0 would give
            // sum(y^2 - 2ay) = -13a^2 != 0 mod 169.
            if (row.front() == row.back() && row.front() != 0)
                continue;
            rows.push_back(row);
        }
    });
    std::sort(rows.begin(), rows.end());
    assert(rows.size() == 53 && std::adjacent_find(rows.begin(), rows.end()) == rows.end());
    return rows;
}

// For each selected slot, consider the still-unassigned residues on BOTH
// sides. If there are at most four distinct ones and they omit this slot's
// residue, a degree <= 5 polynomial F fixes its lift u in y = r + 13u.
// Use F' = 60 times the product of (x-s) over those remaining residues.
// F has integer coefficients and zero constant term. Then sum F(y) = 0
// mod 169, since all target power sums are multiples of 169.
struct LiftRule {
    bool active = false;
    int constant = 0;
    Half weights{};
};

LiftRule rule(const Row& row, int start, int slot) {
    std::set<int> pending;
    for (int i = 0; i < 13; ++i)
        if (i < start || i > start+slot)
            pending.insert(row[i]);
    const int current = row[start+slot];
    if (pending.size() > 4 || pending.count(current))
        return {};

    std::array<int64_t, 5> derivative{60};
    int degree = 0;
    for (int s : pending) {
        ++degree;
        for (int j = degree; j >= 1; --j)
            derivative[j] = derivative[j-1] - s*derivative[j];
        derivative[0] *= -s;
    }
    auto slope = [&](int r) {
        int64_t value = 0;
        for (int j = degree; j >= 0; --j)
            value = value*r + derivative[j];
        return modulo(value);
    };
    int64_t total = 0;
    for (int r : row) {
        int64_t power = 1;
        for (int j = 0; j <= degree; ++j) {
            power *= r;
            total += power * (derivative[j]/(j+1));
        }
    }
    assert(total % 13 == 0 && slope(current) != 0);
    int inverse = 1;
    while (modulo(inverse*slope(current)) != 1)
        ++inverse;
    // F(r+13u) = F(r) + 13u F'(r) mod 169.
    LiftRule result;
    result.active = true;
    result.constant = modulo(-(total/13)*inverse);
    for (int j = 0; j < slot; ++j)
        result.weights[j] = modulo(-slope(row[start+j])*inverse);
    return result;
}

// Join on the first and fifth moments. The absolute first moment of
// any trial sum is at most 13*85 < 2048, so cancellation is exact.
int64_t signature(int64_t y) {
    return 2048*y*y*y*y*y + y;
}

template <class Emit>
void enumerate(const Row& row, int start, int length, const Emit& emit) {
    Half selected{}, lifts{};
    std::array<LiftRule, 7> rules{};
    for (int i = 0; i < length; ++i)
        rules[i] = rule(row, start, i);
    auto visit = [&](auto&& self, int i, int64_t score) -> void {
        if (i == length) {
            emit(score, selected);
            return;
        }
        const int residue = row[start+i];
        int first = residue;
        int stride = 13;
        const auto& filter = rules[i];
        if (filter.active) {
            int u = filter.constant;
            for (int j = 0; j < i; ++j)
                u += filter.weights[j]*lifts[j];
            first += 13*modulo(u);
            stride = 169;
        }
        int minimum = -bound;
        if (i > 0 && row[start+i-1] == residue)
            minimum = selected[i-1]+1;
        first = minimum + modulo(first-minimum, stride);
        for (int y = first; y <= bound; y += stride) {
            selected[i] = y;
            lifts[i] = (y-residue)/13;
            self(self, i+1, score+signature(y));
        }
    };
    visit(visit, 0, 0);
}

std::set<Row> all_solutions(const Moments& target) {
    int64_t sixes = 0, sevens = 0, pairs = 0;
    std::set<Row> results;
    for (const auto& row : patterns()) {
        std::unordered_multimap<int64_t, Half> table;
        enumerate(row, 0, 6, [&](int64_t score, const Half& left) {
            table.emplace(score, left);
            ++sixes;
        });
        enumerate(row, 6, 7, [&](int64_t score, const Half& right) {
            ++sevens;
            auto [it, end] = table.equal_range(-score);
            for (; it != end; ++it) {
                const auto& left = it->second;
                if (row[5] == row[6] && left[5] >= right[0])
                    continue;
                ++pairs;
                Row values{};
                std::copy_n(left.begin(), 6, values.begin());
                std::copy_n(right.begin(), 7, values.begin()+6);
                const auto actual = moments(values);
                assert(actual[0] == 0 && actual[4] == 0);
                if (actual != target)
                    continue;
                for (int i = 0; i < 13; ++i)
                    assert(modulo(values[i]) == row[i]);
                std::sort(values.begin(), values.end());
                assert(std::adjacent_find(values.begin(), values.end()) == values.end());
                assert(permits_center(values));
                const bool fresh = results.insert(values).second;
                assert(fresh);
            }
        });
    }
    std::cout << "Sixes, sevens, exact first/fifth matches: "
              << sixes << ' ' << sevens << ' ' << pairs << '\n';
    return results;
}

// A separate smaller census with reflection imposed, using two positive triples.
std::set<Row> reflected_solutions(const Moments& target) {
    using Triple = std::array<int, 3>;
    std::unordered_multimap<int, Triple> table;
    for (int x = 1; x <= bound; ++x)
        for (int y = x+1; y <= bound; ++y)
            for (int z = y+1; z <= bound; ++z)
                table.emplace(x*x+y*y+z*z, Triple{x,y,z});
    std::set<Row> results;
    for (const auto& [sum, a] : table) {
        auto [it, end] = table.equal_range(target[1]/2 - sum);
        for (; it != end; ++it) {
            const auto& b = it->second;
            if (a[2] >= b[0])
                continue;
            Row values{-b[2],-b[1],-b[0],-a[2],-a[1],-a[0],0,
                        a[0],a[1],a[2],b[0],b[1],b[2]};
            if (moments(values) == target)
                results.insert(values);
        }
    }
    return results;
}

int main() {
    Row line{};
    for (int i = 0; i < 13; ++i)
        line[i] = 13*(i-6);
    const Moments target = moments(line);
    auto answers = all_solutions(target);
    const auto triples = reflected_solutions(target);
    assert(triples.size() == 18);
    assert(answers.count(line) == 1);
    std::set<Row> reflected;
    for (const auto& row : answers) {
        Row opposite{};
        for (int i = 0; i < 13; ++i)
            opposite[i] = -row[12-i];
        assert(answers.count(opposite) == 1);
        if (opposite == row)
            reflected.insert(row);
    }
    for (const auto& row : triples)
        assert(permits_center(row) == (reflected.count(row) == 1));
    assert(std::includes(triples.begin(), triples.end(), reflected.begin(), reflected.end()));
    std::cout << "Direct reflected census before/after coprimality: "
              << triples.size() << ' ' << reflected.size() << '\n';
    std::cout << "All, reflected, asymmetric: " << answers.size() << ' '
              << reflected.size() << ' ' << answers.size()-reflected.size() << '\n';
    for (const auto& row : answers) {
        for (int y : row)
            std::cout << y << ' ';
        std::cout << '\n';
    }
}
