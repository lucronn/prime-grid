// Read one sorted pattern of thirteen residues per line. Join whole residue classes.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

constexpr int bound = 85;
constexpr int second = 182*13*13;
constexpr int fourth = 4550*13*13*13*13;
constexpr int buckets = 1 << 20;
using Counts = std::array<int, 13>;

struct Partial {
    int sum = 0, squares = 0, cubes = 0, fourths = 0;
    std::int64_t fifths = 0;
    std::array<std::int8_t, 13> values{};
    int size = 0;

    void add(int y) {
        sum += y;
        squares += y*y;
        cubes += y*y*y;
        fourths += y*y*y*y;
        fifths += std::int64_t(y)*y*y*y*y;
        values[size++] = std::int8_t(y);
    }

    void extend(const Partial& other) {
        sum += other.sum;
        squares += other.squares;
        cubes += other.cubes;
        fourths += other.fourths;
        fifths += other.fifths;
        for (int i = 0; i < other.size; ++i)
            values[size++] = other.values[i];
    }
};

using Block = std::vector<Partial>;
using Groups = std::vector<Block>;

void select_class(int first, int count, Partial part, Block& out) {
    if (!count) {
        out.push_back(part);
        return;
    }
    for (int y = first; y + 13*(count-1) <= bound; y += 13) {
        Partial next = part;
        next.add(y);
        if (next.squares <= second && next.fourths <= fourth)
            select_class(y+13, count-1, next, out);
    }
}

template<typename Action>
void visit(const Groups& groups, std::size_t i, const Partial& prefix, Action& action) {
    if (i == groups.size()) {
        action(prefix);
        return;
    }
    for (const auto& item : groups[i]) {
        if (prefix.squares + item.squares > second || prefix.fourths + item.fourths > fourth)
            continue;
        Partial next = prefix;
        next.extend(item);
        visit(groups, i+1, next, action);
    }
}

int bucket(int sum, int squares, int cubes) {
    // Mix three integer coordinates. Every hit is checked on all five powers.
    std::uint32_t key = std::uint32_t(sum)*2654435761U;
    key += std::uint32_t(squares)*2246822519U;
    key += std::uint32_t(cubes)*3266489917U;
    return key >> 12;
}

struct Entry {
    Partial part;
    int previous;
};

void search(const Counts& counts, std::int64_t& visits) {
    Groups blocks;
    for (int r = 0; r < 13; ++r) {
        if (!counts[r]) continue;
        blocks.emplace_back();
        select_class(-bound+(bound+r)%13, counts[r], {}, blocks.back());
        if (blocks.back().empty()) return;
    }
    std::sort(blocks.begin(), blocks.end(),
              [](const Block& a, const Block& b) { return a.size() > b.size(); });
    Groups sides[2];
    std::int64_t sizes[] = {1, 1};
    for (auto& b : blocks) {
        int side = sizes[0] > sizes[1];
        sizes[side] *= b.size();
        sides[side].push_back(std::move(b));
    }
    int small = sizes[0] > sizes[1];
    std::vector<int> heads(buckets, -1);
    std::vector<Entry> table;
    table.reserve(sizes[small]);
    auto save = [&](const Partial& p) {
        auto& head = heads[bucket(p.sum, p.squares, p.cubes)];
        table.push_back({p, head});
        head = int(table.size())-1;
    };
    visit(sides[small], 0, {}, save);
    visits += table.size();
    auto join = [&](const Partial& p) {
        ++visits;
        int head = heads[bucket(-p.sum, second-p.squares, -p.cubes)];
        for (int i = head; i != -1; i = table[i].previous) {
            const Partial& q = table[i].part;
            if (p.cubes+q.cubes || p.fourths+q.fourths != fourth || p.fifths+q.fifths ||
                p.sum+q.sum || p.squares+q.squares != second) continue;
            Partial answer = p;
            answer.extend(q);
            assert(answer.size == 13);
            std::sort(answer.values.begin(), answer.values.end());
            for (int y : answer.values) std::cout << y << ' ';
            std::cout << '\n';
        }
    };
    visit(sides[1-small], 0, {}, join);
}

int main() {
    int r, total = 0;
    std::int64_t visits = 0;
    while (std::cin >> r) {
        Counts counts{};
        ++counts.at(r);
        for (int i = 1; i < 13; ++i) {
            if (!(std::cin >> r)) return 1;
            ++counts.at(r);
        }
        search(counts, visits);
        ++total;
    }
    std::cerr << "Patterns " << total << " partial selections " << visits << '\n';
    return total == 53 ? 0 : 1;
}
