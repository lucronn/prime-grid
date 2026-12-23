// Independent transfer replay. Run from the directory holding the frozen history TSV.
#define GFN_HISTORY_SIEVE_ONLY
#include "gfn_discovery_history_check.cpp"

struct Panel {
    unsigned level, lo, hi;  // Half-open interval in m = B/2.
    Bits common;
    std::vector<unsigned> reports;

    Panel(unsigned n, unsigned first, unsigned end)
        : level(n), lo(first*span), hi(end*span), common(eligible(lo, hi)) {
        // Every block starts at an even m. Keep only v2(B) = 1.
        for (Word& word : common) word &= 0xaaaaaaaaaaaaaaaaULL;

        std::ifstream file("gfn_discovery_history.tsv");
        assert(file);
        std::string line;
        while (std::getline(file, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream row(line);
            unsigned report_level, base;
            assert(row >> report_level);
            if (report_level != level) continue;
            assert(row >> base);
            assert(base%2 == 0 && lo <= base/2 && base/2 < hi);
            if (contains(common, base/2-lo)) {
                assert(reports.empty() || reports.back() < base);
                reports.push_back(base);
            }
        }
        assert(file.eof() && !reports.empty());
        sieve(common, 2u << level, 1u << 30);
    }

    void sieve(Bits& live, unsigned lower, unsigned limit) const {
        const unsigned stride = 2u << level;
        assert(lower%stride == 0 && limit%stride == 0);
        unsigned moduli = 0;
        for (unsigned q = lower+1; q < limit; q += stride) {
            if (!is_prime(q)) continue;
            ++moduli;
            screen(live, lo, hi, level, q);
            for (unsigned base : reports) {
                assert(power(base, 1u << level, q) != q-1);
            }
        }
        for (unsigned base : reports) assert(contains(live, base/2-lo));
        std::cerr << "n=" << level << " q<" << limit << " band primes=" << moduli
                  << " eligible reports rejected=0\n";
    }

    template<class Visit>
    void block(unsigned index, Visit visit) const {
        const unsigned first = index*span-lo;
        for (unsigned i = first; i < first+span; i += 64) {
            Word live = common[i/64];
            while (live) {
                visit(2*(lo+i+__builtin_ctzll(live)));
                live &= live-1;
            }
        }
    }
};

constexpr std::array<unsigned, 14> primes{3,5,7,11,13,17,19,23,29,31,37,41,43,47};
constexpr unsigned pairs = primes.size()*(primes.size()-1)/2;
using Table = std::array<std::array<unsigned, 81>, pairs>;

// Tabulate the four polynomial tests once per residue modulo r^2.
static auto support_codes() {
    std::array<std::array<std::uint8_t, 47*47>, primes.size()> codes{};
    for (unsigned i = 0; i < primes.size(); ++i) {
        const int r = primes[i];
        for (int x = 0; x < r*r; ++x) {
            const std::array<int, 4> terms{x, x-1, x+1, x*x+1};
            for (unsigned j = 0; j < terms.size(); ++j) {
                if (terms[j]%r != 0) continue;
                assert(codes[i][x] == 0);
                codes[i][x] = j+1+4*(terms[j]%(r*r) == 0);
            }
        }
    }
    return codes;
}

static const auto codes = support_codes();

template<class Visit>
static void cells(unsigned base, Visit visit) {
    std::array<unsigned, primes.size()> positions;
    for (unsigned i = 0; i < primes.size(); ++i) {
        const unsigned r = primes[i];
        positions[i] = codes[i][base%(r*r)];
    }
    unsigned pair = 0;
    for (unsigned i = 0; i < primes.size(); ++i) {
        for (unsigned j = i+1; j < primes.size(); ++j) {
            visit(pair++, 9*positions[i]+positions[j]);
        }
    }
    assert(pair == pairs);
}

static Table train() {
    const Panel panel(16, 64, 144);
    Table population{}, hits{};
    Word total = 0;
    for (unsigned b = panel.lo/span; b < panel.hi/span; ++b) {
        panel.block(b, [&](unsigned base) {
            ++total;
            cells(base, [&](unsigned pair, unsigned cell) { ++population[pair][cell]; });
        });
    }
    for (unsigned base : panel.reports) {
        cells(base, [&](unsigned pair, unsigned cell) { ++hits[pair][cell]; });
    }
    const Word reported = panel.reports.size();
    assert(total >= reported && reported > 0);
    std::cerr << "n=16 M=" << total << " H=" << reported << '\n';

    Table scores{};
    for (unsigned pair = 0; pair < pairs; ++pair) {
        Word count_sum = 0, hit_sum = 0;
        for (unsigned cell = 0; cell < scores[pair].size(); ++cell) {
            const Word m = population[pair][cell], h = hits[pair][cell];
            assert(h <= m);
            count_sum += m;
            hit_sum += h;
            const __uint128_t numerator = (__uint128_t{total}*h + 128*reported) << 30;
            const __uint128_t denominator = __uint128_t{total}*(m+128);
            scores[pair][cell] = static_cast<unsigned>(numerator/denominator);
        }
        assert(count_sum == total && hit_sum == reported);
    }
    return scores;
}

static Word priority(unsigned n, unsigned base) {
    Word x = Word{20261222600}+base+n;
    x = (x ^ (x >> 30))*0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27))*0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

struct Candidate {
    Word key, score;
    unsigned offset;
    bool deep, reported;
};

static void summarize(unsigned block, std::vector<Candidate>& rows, std::ifstream& frozen) {
    const auto common = rows.size();
    const auto quota = common-common/5;
    std::vector<unsigned char> flags(span/2);
    for (const auto& row : rows) flags[row.offset] = row.deep ? 3 : 1;
    const auto reported = [](const Candidate& row) { return row.reported; };
    const auto deep = [](const Candidate& row) { return row.deep; };
    const auto by_key = [](const Candidate& a, const Candidate& b) { return a.key < b.key; };
    const auto by_score = [&](const Candidate& a, const Candidate& b) {
        return a.score == b.score ? by_key(a,b) : a.score > b.score;
    };
    const auto select = [&](auto better, unsigned bit) {
        assert(quota <= rows.size());
        const auto cut = rows.begin()+quota;
        if (cut != rows.end()) std::nth_element(rows.begin(), cut, rows.end(), better);
        for (auto it = rows.begin(); it != cut; ++it) flags[it->offset] |= bit;
        return std::count_if(rows.begin(), cut, reported);
    };
    const auto reports = std::count_if(rows.begin(), rows.end(), reported);
    const auto key_hits = select(by_key, 4);
    const auto score_hits = select(by_score, 8);
    const auto overlap = std::count_if(rows.begin(), rows.begin()+quota, deep);
    rows.erase(std::partition(rows.begin(), rows.end(), deep), rows.end());
    const auto deep_key_hits = select(by_key, 16);
    const auto deep_score_hits = select(by_score, 32);
    std::vector<unsigned char> saved(flags.size());
    frozen.read(reinterpret_cast<char*>(saved.data()), saved.size());
    assert(frozen && saved == flags);
    std::cout << block << ' ' << common << ' ' << rows.size() << ' ' << quota
              << ' ' << reports << ' ' << key_hits << ' ' << score_hits
              << ' ' << deep_key_hits << ' ' << deep_score_hits << ' ' << overlap << '\n';
}

int main(int argc, char** argv) {
    assert(argc == 2);
    std::ifstream frozen(argv[1], std::ios::binary);
    assert(frozen);
    const Table scores = train();
    const Panel test(17, 16, 64);
    Bits deep = test.common;
    test.sieve(deep, 1u << 30, 1u << 31);
    auto next = test.reports.begin();
    std::vector<Candidate> rows;
    rows.reserve(span/3+1);
    for (unsigned b = test.lo/span; b < test.hi/span; ++b) {
        rows.clear();
        test.block(b, [&](unsigned base) {
            Word score = 0;
            cells(base, [&](unsigned pair, unsigned cell) { score += scores[pair][cell]; });
            const bool reported = next != test.reports.end() && *next == base;
            if (reported) ++next;
            rows.push_back({priority(test.level, base), score, (base%(2*span))/4,
                            contains(deep, base/2-test.lo), reported});
        });
        summarize(b, rows, frozen);
    }
    assert(next == test.reports.end() && frozen.peek() == std::char_traits<char>::eof());
}
