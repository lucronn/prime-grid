// Independent historical gap replay. Only the reported positions need selection ranks.
#define GFN_HISTORY_SIEVE_ONLY
#include "gfn_discovery_history_check.cpp"

#include <ctime>

constexpr std::array<unsigned, 3> depths{27, 29, 30};
using Screens = std::array<Bits, 3>;
using Counts = std::array<unsigned, 3>;

static double elapsed(std::clock_t start) {
    return double(std::clock()-start)/CLOCKS_PER_SEC;
}

static std::vector<unsigned> archive(unsigned n, unsigned lo, unsigned hi) {
    std::ifstream file("gfn_discovery_history.tsv");
    assert(file);
    std::vector<unsigned> bases;
    std::string line;
    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream row(line);
        unsigned level, base;
        assert(row >> level >> base);
        if (level != n) continue;
        assert(base%2 == 0 && lo <= base/2 && base/2 < hi);
        assert(bases.empty() || bases.back() < base);
        bases.push_back(base);
    }
    return bases;
}

static Screens sieve(unsigned n, unsigned lo, unsigned hi, std::vector<unsigned>& reports) {
    Screens masks;
    masks[0] = eligible(lo, hi);
    const unsigned delta = 2u << n;
    unsigned q = delta+1;
    std::vector<unsigned> moduli;
    for (unsigned stage = 0; stage < depths.size(); ++stage) {
        const auto start = std::clock();
        if (stage) masks[stage] = masks[stage-1];
        for (; q < (1u << depths[stage]); q += delta) {
            if (is_prime(q)) {
                screen(masks[stage], lo, hi, n, q);
                moduli.push_back(q);
            }
        }
        std::cerr << n << " depth " << depths[stage] << " band CPU " << elapsed(start)
                  << " cumulative moduli " << moduli.size() << '\n';
    }
    const auto start = std::clock();
    for (unsigned base : reports) {
        for (unsigned prime : moduli) {
            assert(power(base, 1u << n, prime) != prime-1);
        }
    }
    reports.erase(std::remove_if(reports.begin(), reports.end(), [&](unsigned base) {
        return !contains(masks.back(), base/2-lo);
    }), reports.end());
    assert(reports.size() == (n == 16 ? 1903 : 630));
    std::cerr << n << " direct report checks CPU " << elapsed(start) << '\n';
    return masks;
}

static Word priority(unsigned n, unsigned base) {
    Word x = Word{20261222600}+base+n;
    x = (x ^ (x >> 30))*0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27))*0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

struct Candidate {
    Word key;
    unsigned gap;
    unsigned last;
};

static unsigned gap(const std::vector<unsigned>& bases, unsigned i) {
    const unsigned size = bases.size();
    const unsigned before = i < 8 ? bases[i+size-8]-2*span : bases[i-8];
    const unsigned after = i+8 >= size ? bases[i+8-size]+2*span : bases[i+8];
    assert(before < bases[i] && bases[i] < after);
    return after-before;
}

struct Outcomes {
    unsigned reports = 0;
    unsigned occupied = 0;
    unsigned lost_single = 0;
    unsigned lost_multiple = 0;

    void add(unsigned original, unsigned retained) {
        assert(retained <= original);
        reports += retained;
        occupied += retained != 0;
        lost_single += original == 1 && !retained;
        lost_multiple += original > 1 && !retained;
    }

    void print(const char* label) const {
        std::cerr << label << " hits " << reports << " occupied " << occupied
                  << " lost single/multiple " << lost_single << '/' << lost_multiple;
    }
};

struct Totals {
    Counts live{}, selected{};
    unsigned groups = 0, singleton = 0, multiple = 0, hits = 0;
    std::array<Outcomes, 3> uniform{}, scored{};

    void print(unsigned n) const {
        std::cerr << n << " groups " << groups << " singleton " << singleton
                  << " multiple " << multiple << " reports " << hits << '\n';
        for (unsigned stage = 0; stage < depths.size(); ++stage) {
            std::cerr << n << " depth " << depths[stage] << " live " << live[stage]
                      << " saved " << live[0]-live[stage] << " selected " << selected[stage];
            uniform[stage].print(" uniform");
            if (stage != 2) scored[stage].print(" scored");
            std::cerr << '\n';
        }
    }
};

// Counts partitioned by the last screen passed become counts in each survivor set.
static void cumulative(Counts& counts) {
    counts[1] += counts[2];
    counts[0] += counts[1];
}

static void evaluate(unsigned n, unsigned block, unsigned group, const std::vector<Candidate>& rows,
                     const std::vector<unsigned>& reports, Totals& totals) {
    const unsigned c = rows.size();
    const unsigned slots = c-c/10;
    Counts live{}, uniform{}, scored{};
    for (const Candidate& row : rows) ++live[row.last];
    cumulative(live);
    for (unsigned index : reports) {
        const Candidate& target = rows.at(index);
        assert(target.last == 2);
        Counts earlier{}, higher{};
        for (const Candidate& row : rows) {
            const bool precedes = row.key < target.key;
            earlier[row.last] += precedes;
            higher[row.last] += row.gap > target.gap || (row.gap == target.gap && precedes);
        }
        cumulative(earlier);
        cumulative(higher);
        for (unsigned stage = 0; stage < depths.size(); ++stage) {
            uniform[stage] += earlier[stage] < slots;
            scored[stage] += higher[stage] < slots;
        }
    }
    ++totals.groups;
    totals.singleton += reports.size() == 1;
    totals.multiple += reports.size() > 1;
    totals.hits += reports.size();
    for (unsigned stage = 0; stage < depths.size(); ++stage) {
        totals.live[stage] += live[stage];
        totals.selected[stage] += std::min(live[stage], slots);
        totals.uniform[stage].add(reports.size(), uniform[stage]);
        if (stage != 2) totals.scored[stage].add(reports.size(), scored[stage]);
        std::cout << n << ' ' << block << ' ' << group << ' ' << c << ' ' << depths[stage]
                  << ' ' << live[stage] << ' ' << reports.size() << ' ' << uniform[stage]
                  << ' ' << (stage == 2 ? -1 : int(scored[stage])) << '\n';
    }
}

static void verify(unsigned n, unsigned first, unsigned end) {
    const auto start = std::clock();
    const unsigned lo = first*span, hi = end*span;
    auto reports = archive(n, lo, hi);
    const auto masks = sieve(n, lo, hi, reports);
    const auto grouping = std::clock();
    auto next = reports.begin();
    Totals totals;
    std::vector<unsigned> bases;
    bases.reserve(span/2);
    for (unsigned b = first; b < end; ++b) {
        bases.clear();
        for (unsigned offset = 0; offset < span; offset += 64) {
            Word word = masks[0][((b-first)*span+offset)/64];
            while (word) {
                bases.push_back(2*(b*span+offset+__builtin_ctzll(word)));
                word &= word-1;
            }
        }
        const double height = (1u << n)*std::log(2*b*span+span);
        const unsigned m = std::lround(bases.size()*1.781072417990198*27/height);
        assert(m > 0);
        const unsigned c = bases.size()/m;
        std::vector<Candidate> rows(c);
        std::vector<unsigned> report_indices;
        for (unsigned g = 0; g < m; ++g) {
            report_indices.clear();
            for (unsigned j = 0; j < c; ++j) {
                const unsigned rank = g*c+j;
                const unsigned base = bases[rank];
                const unsigned pos = base/2-lo;
                const unsigned last = contains(masks[1], pos)+contains(masks[2], pos);
                rows[j] = {priority(n, base), gap(bases, rank), last};
                if (next != reports.end() && *next == base) {
                    report_indices.push_back(j);
                    ++next;
                }
            }
            evaluate(n, b, g, rows, report_indices, totals);
        }
    }
    // The original contiguous grouping excluded no eligible reports on either panel.
    assert(next == reports.end());
    totals.print(n);
    std::cerr << n << " grouping CPU " << elapsed(grouping) << " total CPU " << elapsed(start) << '\n';
}

int main() {
    verify(16, 64, 144);
    verify(17, 16, 64);
}
