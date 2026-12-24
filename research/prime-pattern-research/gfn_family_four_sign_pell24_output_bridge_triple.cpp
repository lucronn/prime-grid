// Enumerate the positive primitive input scales supporting three cheap
// destinations. Pass the five columns of overlap_verify --rays on stdin.
#include "gfn_family_four_sign_pell24_output_bridge_common.h"
#include <iostream>

namespace {
using namespace bridge;
struct Mark { int field, slot, prime; };
constexpr Mark marks[]{
    {1,2,53}, {1,3,29}, {1,4,23}, {2,3,41}, {2,4,29}, {3,1,23},
    {3,2,41}, {4,1,17}, {4,3,23}, {4,4,37}, {5,4,71}
};
using Group = std::array<int,3>;

Row steps(Group group) {
    Row d{1,1,1,1,1};
    for (auto [f,i,p] : marks)
        if (std::find(group.begin(), group.end(), f) != group.end())
            d[i] = std::lcm(d[i], Integer(p));
    return d;
}

Integer sum(const Row& v) {
    return std::accumulate(v.begin(), v.end(), Integer(0));
}

struct Census {
    std::vector<Row> forms = words();
    std::array<std::vector<Row>,5> lists;
    std::array<Destination,6> targets;
    std::set<Row> hits;
    Integer projected = 0, completions = 0, passing = 0, restored = 0;

    Census() {
        for (int i = 0; i < 5; ++i) lists[i] = normals(forms,i);
        for (int f = 0; f < 6; ++f) targets[f].init(fields[f], lists);
    }

    // No information about the omitted coordinate is needed here.
    bool possible(const Row& v, int f, int omit) {
        auto& dest = targets[f];
        auto& test = dest.tests[f == 0 ? 4-omit : omit];
        Row target{};
        for (int i = 0; i < 5; ++i) target[i] = v[i]*dest.scale[i];
        for (const Row& h : test.candidates(v))
            if (dot(h,target) == 0) return true;
        return false;
    }

    void restore(Row v, Group group, int slot, Integer step, int missing_prime) {
        Integer room = limit-sum(v);
        if (room < step) return;
        ++projected;
        completions += room/step;
        for (int f : group)
            if (f >= 0 && !possible(v,f,slot)) return;
        ++passing;
        for (Integer x = step; x <= room; x += step) {
            if (missing_prime && x%missing_prime == 0) continue;
            v[slot] = x;
            if (divisor(v) != 1) continue;
            ++restored;
            bool ok = true;
            for (int f : group)
                if (f >= 0 && !targets[f].cheap(v,forms)) {
                    ok = false;
                    break;
                }
            if (ok) hits.insert(v);
        }
    }

    void report(const char* label) {
        std::cerr << label << ": projections, completions, passing, primitive restores, cumulative hits "
                  << projected << ' ' << completions << ' ' << passing << ' '
                  << restored << ' ' << hits.size() << '\n';
        projected = completions = passing = restored = 0;
    }

    void unforced() {
        for (int f = 2; f < 6; ++f) for (int h = 1; h < f; ++h) for (int j = 0; j < h; ++j) {
            Group group{f,h,j};
            Row d = steps(group);
            assert(d[0] == 1);
            if (sum(d) > limit) continue;
            for (Integer a = d[1]; a < limit; a += d[1])
                for (Integer b = d[2]; a+b < limit; b += d[2])
                    for (Integer c = d[3]; a+b+c < limit; c += d[3])
                        for (Integer e = d[4]; a+b+c+e < limit; e += d[4])
                            restore({0,a,b,c,e}, group, 0, 1, 0);
        }
        assert(projected == 14'602'802 && completions == 6'317'541'488);
        assert(passing == 653 && restored == 322'470 && hits.size() == 42);
        report("No forced rows");
    }

    void one_forced() {
        for (const Mark& mark : marks) {
            const int f = mark.field, i = mark.slot, p = mark.prime;
            std::vector<std::pair<Group,Row>> others;
            for (int h = 1; h < 6; ++h) for (int j = 0; j < h; ++j) {
                if (h == f || j == f) continue;
                // The projected plane plus axis i certifies row f.
                Group group{h,j,-1};
                Row d = steps(group);
                if (sum(d) <= limit) others.emplace_back(group,d);
            }
            for (const auto& plane : positive_planes(forms,i)) {
                lattice(plane, fields[f], [&](const Row& v) {
                    for (const auto& [group,d] : others) {
                        int k = 0;
                        while (k < 5 && v[k]%d[k] == 0) ++k;
                        if (k == 5) restore(v, group, i, d[i], p);
                    }
                });
            }
        }
        assert(projected == 987'507 && completions == 19'112'567);
        assert(passing == 1'653 && restored == 124'391 && hits.size() == 42);
        report("One forced row");
    }

    void two_forced() {
        Row v{}, previous{};
        int count = 0;
        while (std::cin >> v[0] >> v[1] >> v[2] >> v[3] >> v[4]) {
            assert(v > previous && divisor(v) == 1 && sum(v) <= limit);
            assert(*std::min_element(v.begin(), v.end()) > 0);
            previous = v;
            ++count;
            int cheap = 0;
            for (auto& dest : targets)
                if (dest.cheap(v,forms)) ++cheap;
            if (cheap >= 3) hits.insert(v);
        }
        assert(std::cin.eof() && count == 15431 && hits.size() == 4);
        std::cerr << "At least two forced rows: inputs, cumulative hits "
                  << count << ' ' << hits.size() << '\n';
    }
};
} // namespace

int main() {
    Census census;
    census.two_forced();
    census.one_forced();
    census.unforced();
    for (const auto& v : census.hits) {
        assert(8*v[1] == 5*v[2]);
        for (int f = 0; f < 6; ++f)
            assert(census.targets[f].cheap(v,census.forms) == (f == 0 || f == 2 || f == 5));
        for (int i = 0; i < 5; ++i) std::cout << (i ? " " : "") << v[i];
        std::cout << '\n';
    }
    return std::cout ? 0 : 1;
}
