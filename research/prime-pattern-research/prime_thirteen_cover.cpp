// Enumerate minimum sets of observed primes witnessing all 121 nonzero residues.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdint>

using Set = unsigned __int128;
using Clauses = std::array<Set, 121>;
constexpr int marks = 105;
constexpr int budget = 34;

int count(Set bits) {
    return __builtin_popcountll(bits) + __builtin_popcountll(bits >> 64);
}

void search(const Clauses& required, int size, Set chosen, Set excluded) {
    // Singleton clauses force their only remaining site. No later choice
    // can exclude that site, so gather the whole batch before branching.
    Set forced = 0;
    for (int i = 0; i < size; ++i) {
        Set available = required[i] & ~excluded;
        if (!available) return;
        if (!(available & (available - 1))) forced |= available;
    }
    chosen |= forced;
    int left = budget - count(chosen);
    if (left < 0) return;

    Clauses pending;
    int length = 0;
    Set branch = 0;
    int smallest = marks + 1;
    Set used = 0;
    for (int i = 0; i < size; ++i) {
        Set clause = required[i] & ~excluded;
        if (clause & forced) continue;
        pending[length++] = clause;
        // Each disjoint clause needs a separate additional site.
        if (!(used & clause)) {
            if (--left < 0) return;
            used |= clause;
        }
        int choices = count(clause);
        if (choices < smallest) {
            smallest = choices;
            branch = clause;
        }
    }
    if (!length) {
        assert(count(chosen) == budget);
        for (int i = 0; i < marks; ++i)
            if (chosen & (Set(1) << i)) std::printf("%d ", i);
        std::puts("");
        return;
    }

    // Partition solutions by their first chosen site in this clause.
    Set earlier = 0;
    while (branch) {
        Set site = branch & -branch;
        Clauses child;
        int remaining = 0;
        for (int i = 0; i < length; ++i)
            if (!(pending[i] & site)) child[remaining++] = pending[i];
        search(child, remaining, chosen | site, earlier);
        earlier |= site;
        branch ^= site;
    }
}

int main() {
    std::array<long long, marks> values;
    for (auto& n : values) {
        if (std::scanf("%lld", &n) != 1 || n <= 31) return 1;
    }
    Clauses required;
    int size = 0;
    for (int q : {31, 29, 23, 19, 17, 5, 3, 2}) {
        for (int r = 1; r < q; ++r) {
            Set choices = 0;
            for (int i = 0; i < marks; ++i)
                if (values[i] % q == r) choices |= Set(1) << i;
            assert(choices && size < int(required.size()));
            required[size++] = choices;
        }
    }
    assert(size == int(required.size()));
    std::stable_sort(required.begin(), required.end(), [](Set a, Set b) {
        return count(a) < count(b);
    });
    search(required, size, 0, 0);
}
