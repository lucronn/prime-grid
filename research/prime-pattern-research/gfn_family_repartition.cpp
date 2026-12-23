// A load certificate for the fixed price-ordered list, allowing every two-factor split.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#ifdef NDEBUG
#error Assertions are required for certificate checks
#endif
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using std::array;
using std::cout;
using std::vector;
using Unit = uint64_t;
constexpr Unit ONE = Unit(1) << 40;
constexpr int SIDE = 2675;
constexpr int PAIRS = 1653;
constexpr int TRIPLES = 30856;
constexpr int ROWS = 61*PAIRS;
constexpr int COUNT = ROWS+TRIPLES;
constexpr int TOTAL = 3603715;
constexpr int PREFIX = 3418894;

struct Record {
    uint16_t d;
    uint16_t fields[5];
};
static_assert(sizeof(Record) == 12);

int pair_id(int a, int b) {
    return a+b*(b-1)/2;
}

int triple_id(int a, int b, int c) {
    return ROWS+pair_id(a,b)+c*(c-1)*(c-2)/6;
}

struct Split {
    int row;
    int column;
};

struct Grid {
    array<int,639> base{};
    array<bool,COUNT> native{};

    explicit Grid(std::istream& input) {
        base.fill(-1);
        int next = 0;
        for (int d = 458; d <= 638; d += 2) {
            if (d%3) {
                base[d] = next;
                next += PAIRS;
            }
        }
        assert(next == ROWS);
        for (int i = 0; i < 2*SIDE; ++i) {
            int a, b, c;
            input >> a >> b >> c;
            assert(input && b < c && b >= 0 && c < 58);
            const int label = i < SIDE ? base.at(a)+pair_id(b,c) : triple_id(a,b,c);
            assert(i < SIDE ? base.at(a) >= 0 : 0 <= a && a < b);
            assert(!native.at(label));
            native[label] = true;
        }
    }

    // The two field positions assigned to the row select the complement.
    array<Split,10> splits(const Record& record) const {
        const auto& x = record.fields;
        const int offset = base[record.d];
        array<Split,10> result;
        int index = 0;
        for (int a = 0; a < 5; ++a) {
            for (int b = a+1; b < 5; ++b) {
                int t[3];
                int n = 0;
                for (int j = 0; j < 5; ++j) {
                    if (j != a && j != b) t[n++] = x[j];
                }
                result[index++] = {offset+pair_id(x[a],x[b]), triple_id(t[0],t[1],t[2])};
            }
        }
        return result;
    }
};

constexpr int choose(int n, int k) {
    int value = 1;
    for (int j = 0; j < k; ++j) value = value*(n-j)/(j+1);
    return value;
}

// Colexicographic rank after omitting one field, or keeping all five.
int rank_fields(const Record& record, int skip = 5) {
    int key = 0;
    int position = 0;
    for (int j = 0; j < 5; ++j) {
        if (j != skip) key += choose(record.fields[j], ++position);
    }
    return key;
}

struct Components {
    vector<int> parent;

    Components() : parent(COUNT, -1) {}

    int root(int i) {
        if (parent[i] < 0) return i;
        return parent[i] = root(parent[i]);
    }

    void join(int i, int j) {
        i = root(i);
        j = root(j);
        if (i == j) return;
        if (parent[i] > parent[j]) std::swap(i,j);
        parent[i] += parent[j];
        parent[j] = i;
    }
};

struct Case {
    uint32_t position;
    Split owner;
};

vector<Case> singles(const Grid& grid, const vector<Record>& records, int limit) {
    vector<Case> cases;
    cases.reserve(limit);
    array<int,11> histogram{};
    vector<uint8_t> repeats(choose(58,5));
    array<int,639> frequency{};
    vector<bool> used(COUNT);
    Components graph;
    for (int i = 0; i < limit; ++i) {
        const Record& record = records[i];
        assert(grid.base.at(record.d) >= 0 && record.fields[4] < 58);
        for (int j = 1; j < 5; ++j) assert(record.fields[j-1] < record.fields[j]);
        ++frequency[record.d];
        auto& multiplicity = repeats.at(rank_fields(record));
        ++multiplicity;
        assert(multiplicity <= 61);
        int count = 0;
        Split current{};
        for (const Split& s : grid.splits(record)) {
            if (grid.native[s.row] && grid.native[s.column]) {
                used[s.row] = used[s.column] = true;
                ++count;
                current = s;
            }
        }
        assert(count);
        ++histogram[count];
        if (count == 1) {
            cases.push_back({uint32_t(i), current});
            graph.join(current.row,current.column);
        }
    }
    cout << "List, native multiplicities " << limit;
    for (int n : histogram) if (n) cout << " " << n;
    cout << "\n";
    assert(!cases.empty());
    int active = 0;
    for (int i = 0; i < COUNT; ++i) {
        if (used[i]) {
            assert(graph.root(i) == graph.root(cases.front().owner.row));
            ++active;
        }
    }
    assert(active == (limit == PREFIX ? 5328 : 5350));
    const int multipliers = std::count_if(frequency.begin(),frequency.end(),[](int v){ return v > 0; });
    const int distinct = std::count_if(repeats.begin(),repeats.end(),[](int v){ return v > 0; });
    const int peak = *std::max_element(repeats.begin(),repeats.end());
    cout << "Connected vertices, distinct d, distinct S, maximum uses "
         << active << " " << multipliers << " " << distinct << " " << peak << "\n";
    return cases;
}

struct Certificate {
    vector<uint32_t> preference;
    vector<uint32_t> importance;
};

Certificate propose(const Grid& grid, const vector<Record>& records, const vector<Case>& cases,
                    int limit) {
    // Relaxed initial loads. A cell has one unit from each of its two
    // original endpoints, apportioned among all their private cells.
    vector<int> degree(COUNT);
    for (const auto& c : cases) {
        ++degree[c.owner.row];
        ++degree[c.owner.column];
    }
    vector<double> forced(COUNT), flexible(COUNT);
    for (const auto& c : cases) {
        double weight = 1./degree[c.owner.row]+1./degree[c.owner.column];
        for (const auto& s : grid.splits(records[c.position])) {
            if (s.row == c.owner.row) continue;
            if (grid.native[s.row]) forced[s.column] += weight;
            else if (grid.native[s.column]) forced[s.row] += weight;
            else {
                flexible[s.row] += weight;
                flexible[s.column] += weight;
            }
        }
    }
    vector<double> price(COUNT), momentum(COUNT), preference(COUNT);
    vector<double> weights(cases.size()), total(COUNT), load(COUNT);
    for (int i = 0; i < COUNT; ++i) {
        const double available = std::max(.1,1.-forced[i]);
        price[i] = std::max(1.,flexible[i]/available);
    }
    for (int step = 0; step < 42; ++step) {
        for (int i = 0; i < COUNT; ++i) preference[i] = grid.native[i] ? 0 : 1./price[i];
        std::fill(total.begin(),total.end(),0.);
        for (size_t k = 0; k < cases.size(); ++k) {
            const auto& c = cases[k];
            // Put more weight on private cells whose alternatives have room.
            double product = 1.;
            for (const auto& s : grid.splits(records[c.position])) {
                if (s.row != c.owner.row) product *= preference[s.row]+preference[s.column];
            }
            weights[k] = std::sqrt(std::sqrt(product));
            total[c.owner.row] += weights[k];
            total[c.owner.column] += weights[k];
        }
        std::fill(load.begin(),load.end(),0.);
        for (size_t k = 0; k < cases.size(); ++k) {
            const auto& c = cases[k];
            const double w = weights[k]*(1/total[c.owner.row]+1/total[c.owner.column]);
            for (const auto& s : grid.splits(records[c.position])) {
                if (s.row == c.owner.row) continue;
                const double row = w*preference[s.row]/(preference[s.row]+preference[s.column]);
                load[s.row] += row;
                load[s.column] += w-row;
            }
        }
        const double peak = *std::max_element(load.begin(),load.end());
        if (step == 0 || peak < .997) cout << "Pricing step and peak " << step << " " << peak << "\n";
        if (peak < .997) break;
        for (int i = 0; i < COUNT; ++i) {
            momentum[i] = .72*momentum[i] + .42*std::log(std::max(.001,load[i])/.88);
            price[i] = std::max(1.,std::exp(momentum[i])*price[i]);
            if (price[i] == 1.) momentum[i] = 0.;
        }
    }
    Certificate cert{vector<uint32_t>(COUNT),vector<uint32_t>(limit)};
    for (int i = 0; i < COUNT; ++i) {
        if (!grid.native[i]) cert.preference[i] = std::max(1L,std::lround(preference[i]*(1 << 24)));
    }
    for (size_t k = 0; k < cases.size(); ++k) {
        cert.importance[cases[k].position] = std::max(1L,std::lround(weights[k]*(1 << 24)));
    }
    return cert;
}

constexpr Unit CAP = ONE-ONE/1024;

struct Return {
    int pair_scale;
    Unit load;
};

// For each triple with multiplier b >= 4, move a fraction of the
// remaining load back to each contributing pair if its upper bound
// exceeds CAP. Index the exceptional moves by (d, triple).
void verify_scales(const Grid& grid, const vector<Record>& records, const vector<Case>& cases,
                   const vector<Unit>& mass, const vector<Unit>& columns,
                   const vector<Unit>& upper) {
    vector<vector<Return>> routes(mass.size());
    array<int,160> preferred{};
    Unit peak = 0;
    int repairs = 0;
    for (int b = 4; b <= 638; ++b) {
        vector<int> multiples;
        for (int d = b; d <= 638; d += b) {
            if (grid.base[d] >= 0) multiples.push_back(d);
        }
        if (multiples.empty()) continue;
        vector<Unit> rest(TRIPLES);
        for (int d : multiples) {
            const int a = d/b;
            if (!preferred[a]) preferred[a] = b;
            const int start = grid.base[d]/PAIRS*TRIPLES;
            for (int t = 0; t < TRIPLES; ++t) {
                const int index = start+t;
                assert(columns[index] <= mass[index]);
                const Unit pair = mass[index]-columns[index];
                rest[t] += mass[index]-(preferred[a] == b ? 15*pair/16 : 0);
            }
        }
        for (int t = 0; t < TRIPLES; ++t) {
            peak = std::max(peak,rest[t]);
            if (rest[t] <= CAP) continue;
            ++repairs;
            for (int d : multiples) {
                const int index = grid.base[d]/PAIRS*TRIPLES+t;
                if (mass[index]) routes[index].push_back({d/b,rest[t]});
            }
        }
    }
    vector<Unit> extra(preferred.size()*PAIRS);
    Unit moved = 0;
    for (const auto& c : cases) {
        const auto& record = records[c.position];
        const int start = grid.base[record.d]/PAIRS*TRIPLES;
        for (const auto& s : grid.splits(record)) {
            for (auto [a,load] : routes[start+s.column-ROWS]) {
                const auto numerator = __uint128_t(upper[c.position])*(load-CAP);
                const Unit fee = Unit((numerator+load-1)/load);
                Unit& used = extra[a*PAIRS+s.row%PAIRS];
                used += fee;
                assert(used < ONE/16);
                ++moved;
            }
        }
    }
    cout << "Column repairs, peak, moved, max extra units " << repairs << " " << peak
         << " " << moved << " " << *std::max_element(extra.begin(),extra.end()) << "\n";
}

void verify(const Grid& grid, const vector<Record>& records, const vector<Case>& cases,
            const Certificate& cert) {
    const auto& preference = cert.preference;
    vector<Unit> total(COUNT), load(COUNT);
    for (const auto& c : cases) {
        const Unit h = cert.importance[c.position];
        assert(h && h <= (1u << 28));
        total[c.owner.row] += h;
        total[c.owner.column] += h;
    }
    int active = 0;
    for (int i = 0; i < COUNT; ++i) {
        assert(grid.native[i] == (preference[i] == 0));
        assert(preference[i] <= (1u << 24));
        if (total[i]) ++active;
    }
    assert(active == (cert.importance.size() == PREFIX ? 5328 : 5350));
    vector<Unit> by_four(choose(58,4)), by_five(choose(58,5));
    vector<Unit> mass(61*TRIPLES), columns(61*TRIPLES), upper(cert.importance.size());
    Unit sum = 0;
    for (const auto& c : cases) {
        const Unit h = cert.importance[c.position];
        // Round up each native share, multiplying in 128 bits before division.
        const auto part = [h](Unit divisor) {
            return Unit((__uint128_t(h)*ONE+divisor-1)/divisor);
        };
        const Unit native_column = part(total[c.owner.column]);
        const Unit weight = part(total[c.owner.row])+native_column;
        upper[c.position] = weight;
        sum += weight;
        assert(sum < 2*SIDE*ONE+2*cases.size());
        const auto& record = records[c.position];
        by_five.at(rank_fields(record)) += weight;
        for (int skip = 0; skip < 5; ++skip) by_four.at(rank_fields(record,skip)) += weight;
        const int start = grid.base[record.d]/PAIRS*TRIPLES;
        for (const auto& s : grid.splits(record)) {
            const int index = start+s.column-ROWS;
            mass[index] += weight;
            if (s.row == c.owner.row) {
                columns[index] += native_column;
                continue;
            }
            const Unit p = preference[s.row], q = preference[s.column];
            assert(p+q);
            const Unit row = Unit(__uint128_t(weight)*p/(p+q));
            load[s.row] += row;
            load[s.column] += weight-row;
            columns[index] += weight-row;
        }
    }
    assert(sum >= active*ONE && sum < active*ONE+2*cases.size());
    assert(std::accumulate(load.begin(),load.end(),Unit(0)) == 9*sum);
    assert(std::accumulate(mass.begin(),mass.end(),Unit(0)) == 10*sum);
    for (int i = 0; i < COUNT; ++i) assert(load[i] < ONE && (!grid.native[i] || !load[i]));
    const Unit left = *std::max_element(load.begin(),load.begin()+ROWS);
    const Unit right = *std::max_element(load.begin()+ROWS,load.end());
    cout << "Total upper mass and peak foreign units " << sum << " " << left << " " << right << "\n";
    for (const auto* values : {&by_four,&by_five}) {
        const auto peak = *std::max_element(values->begin(),values->end());
        assert(peak < ONE);
        const auto occupancy = std::count_if(values->begin(),values->end(),[](Unit v){ return v > 0; });
        cout << "Sets, positive, peak units " << values->size() << " " << occupancy << " " << peak << "\n";
    }
    verify_scales(grid,records,cases,mass,columns,upper);
}

void write_certificate(const Certificate& cert, const std::string& file) {
    std::ofstream out(file, std::ios::binary);
    for (const auto* values : {&cert.preference,&cert.importance}) {
        out.write(reinterpret_cast<const char*>(values->data()), values->size()*sizeof(uint32_t));
    }
    out.close();
    assert(out);
}

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "Supply native axes, ordered records and the temporary output directory\n";
        return 1;
    }
    std::ifstream axes(argv[1]);
    Grid grid(axes);
    vector<Record> records(TOTAL);
    std::ifstream input(argv[2], std::ios::binary);
    input.read(reinterpret_cast<char*>(records.data()), sizeof(Record)*TOTAL);
    assert(input && input.peek() == EOF);
    cout << std::setprecision(12);
    for (int end : {PREFIX,TOTAL}) {
        const auto cases = singles(grid,records,end);
        const auto cert = propose(grid,records,cases,end);
        verify(grid,records,cases,cert);
        write_certificate(cert,std::string(argv[3])+(end == PREFIX ? "/prefix.bin" : "/full.bin"));
    }
}
