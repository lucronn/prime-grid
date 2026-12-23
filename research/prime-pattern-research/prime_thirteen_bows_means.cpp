// Every line of a nested 13 by 13 table should have integral prime mean.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using Path = array<int16_t,13>;
constexpr int center = 15113803, step = 30030, limit = 15014;
using Options = array<vector<int>,13>;

bool prime(int n) {
    for (int k=2; k*k<=n; ++k) if (n%k == 0) return false;
    return n>=2;
}

Options rows(int radius) {
    Options values;
    for (int i=0; i<13; ++i) {
        int p = center+(i-6)*step;
        for (int d=6; d<=radius; d+=6)
            if (prime(p-d) && prime(p+d)) values[i].push_back(d);
    }
    return values;
}

struct Curve {
    Path d;
    int k, radius;
};

// At row i, the smallest feasible distance in the next row determines
// whether a right extension is possible. Precompute the allowed moves.
struct Search {
    Options choices;
    array<vector<vector<int>>,12> children;
    array<int,13*limit+1> means{};
    Path current{};
    vector<Curve> curves;
    uint64_t paths = 0;

    explicit Search(int radius) : choices(rows(radius)) {
        for (int k : choices[6]) means[13*k] = k;
        vector<int> bound(choices[12].size(),radius);
        for (int i=11; i>=0; --i) {
            vector<int> before;
            for (int v : choices[i]) {
                auto& moves = children[i].emplace_back();
                for (int j=0; j<int(bound.size()); ++j)
                    if (bound[j] >= v) moves.push_back(j);
                int cap = moves.empty() ? -1 : 2*v-choices[i+1][moves.front()]-1;
                before.push_back(i==0 && !moves.empty() ? radius : cap);
            }
            bound = std::move(before);
        }
        for (int j=0; j<int(bound.size()); ++j)
            if (bound[j]>=0) extend(0, j, 0);
        cout << "All curves " << paths << " prime means " << curves.size() << endl;
    }

    void extend(int i, int index, int sum) {
        int v = choices[i][index];
        current[i] = v;
        sum += v;
        if (i == 12) {
            ++paths;
            if (int k = means[sum]) {
                // Strict concavity puts the average strictly below the middle point.
                assert(k < current[6]);
                curves.push_back({current, k, *max_element(current.begin(),current.end())});
            }
            return;
        }
        int cap = i ? 2*v-current[i-1] : limit+1;
        for (int j : children[i][index]) {
            if (choices[i+1][j] >= cap) break;
            extend(i+1,j,sum);
        }
    }
};

using Word = uint64_t;
using Set = vector<const Curve*>;

// Cumulative row masks. A bit survives all 13 intersections exactly when
// the indexed curve is strictly inside the query (outside in reverse).
struct Index {
    array<vector<vector<Word>>,13> masks;
    const Options& choices;
    bool reverse;
    size_t size = 0;

    Index(const Options& rows, bool backward) : choices(rows), reverse(backward) {
        for (int i=0; i<13; ++i) masks[i].resize(rows[i].size());
    }

    int rank(int i, int v) const {
        const auto& row = choices[i];
        int j = lower_bound(row.begin(),row.end(),v)-row.begin();
        return reverse ? int(row.size())-1-j : j;
    }

    void add(const Curve& entry) {
        size_t pos = size/64;
        Word bit = Word(1) << (size%64);
        for (int i=0; i<13; ++i) {
            auto& table = masks[i];
            if (size%64==0) for (auto& bits : table) bits.push_back(0);
            for (int r=rank(i,entry.d[i])+1; r<int(table.size()); ++r) table[r][pos] |= bit;
        }
        ++size;
    }

    bool contains(const Curve& entry) const {
        if (size == 0) return false;
        array<const Word*,13> data;
        // Endpoint and peak tests usually clear the most bits.
        constexpr int order[13] = {0,12,6,3,9,1,11,4,8,2,10,5,7};
        for (int j=0; j<13; ++j) {
            int i = order[j];
            int r = rank(i,entry.d[i]);
            if (r == 0) return false;
            data[j] = masks[i][r].data();
        }
        for (size_t pos=0; pos<(size+63)/64; ++pos) {
            Word bits = data[0][pos] & data[1][pos] & data[2][pos];
            for (int j=3; j<13 && bits; ++j) bits &= data[j][pos];
            if (bits) return true;
        }
        return false;
    }
};

// For an existence check an already smaller feasible curve can substitute
// for a larger one. Keep all the original curves in the output for counting.
Set supported(const Options& choices, const Set& inner, const Set& outer, bool reverse) {
    Index index(choices,reverse);
    Set result;
    size_t k = 0;
    for (size_t j=0; j<outer.size(); ++j) {
        auto query = reverse ? outer[outer.size()-1-j] : outer[j];
        while (k < inner.size()) {
            auto candidate = reverse ? inner[inner.size()-1-k] : inner[k];
            if (reverse ? candidate->k <= query->k : candidate->k >= query->k) break;
            if (!index.contains(*candidate)) index.add(*candidate);
            ++k;
        }
        if (index.contains(*query)) result.push_back(query);
    }
    if (reverse) std::reverse(result.begin(),result.end());
    return result;
}

using Layers = array<Set,7>;

Layers prune(Search& search) {
    auto& curves = search.curves;
    sort(curves.begin(),curves.end(),[](const Curve& a, const Curve& b) {
        return a.k < b.k || (a.k==b.k && a.d < b.d);
    });
    Layers levels;
    for (auto& entry : curves) levels[1].push_back(&entry);
    for (int i=2; i<=6; ++i) {
        levels[i] = supported(search.choices,levels[i-1],levels[i-1],false);
        cout << "Chains reaching " << i << " ending curves " << levels[i].size() << endl;
        if (levels[i].empty()) return {};
    }
    for (int i=5; i>=1; --i)
        levels[i] = supported(search.choices,levels[i+1],levels[i],true);
    cout << "Curves in a full chain";
    for (int i=1; i<=6; ++i) cout << ' ' << levels[i].size();
    cout << endl;
    stable_sort(levels[6].begin(), levels[6].end(), [](auto a,auto b) { return a->radius<b->radius; });
    cout << "Least radius with prime row and column means " << levels[6][0]->radius << endl;
    return levels;
}

bool inside(const Curve& smaller, const Curve& larger) {
    if (smaller.k>=larger.k) return false;
    for (int i=0; i<13; ++i) if (smaller.d[i]>=larger.d[i]) return false;
    return true;
}

// Signed contribution to the first diagonal, measured in units of six.
int shift(const Curve& entry, int layer) {
    return (entry.d[6+layer]-entry.d[6-layer])/6;
}

using Count = uint64_t;
using Histogram = vector<pair<int,Count>>;

struct Diagonals {
    const Layers& levels;
    array<vector<Histogram>,7> prefixes;
    array<const Curve*,7> selected{};
    array<size_t,7> indices{};
    vector<int> targets;
    int bound;

    Diagonals(const Layers& candidates, int radius) : levels(candidates), bound(radius) {
        // Each layout selects one entry per layer. Check the integer bound
        // before summing counts. The only production count uses the minimum.
        Count possible = 1;
        for (int i=1; i<=6; ++i) {
            if (numeric_limits<Count>::max()/possible < levels[i].size())
                throw overflow_error("Reduce the radius for exact counting");
            possible *= levels[i].size();
        }
    }

    void count() {
        for (auto p : levels[1]) prefixes[1].push_back({{shift(*p,1),1}});
        vector<Count> accumulated(2*bound+1), totals(2*bound+1);
        for (int i=2; i<=6; ++i) {
            for (auto p : levels[i]) {
                int base = bound+shift(*p,i);
                auto& freq = i==6 ? totals : accumulated;
                for (size_t j=0; j<levels[i-1].size(); ++j) {
                    if (!inside(*levels[i-1][j], *p)) continue;
                    for (auto [s,n] : prefixes[i-1][j]) freq[base+s] += n;
                }
                if (i==6) continue;
                auto& histogram = prefixes[i].emplace_back();
                for (int pos=0; pos<=2*bound; ++pos) {
                    if (freq[pos]) histogram.emplace_back(pos-bound,freq[pos]);
                    freq[pos]=0;
                }
            }
        }
        Count chains = 0, all = 0, distinct = 0;
        for (int delta=-bound; delta<=bound; ++delta) {
            Count n = totals[bound+delta];
            chains += n;
            if (!n || delta%13) continue;
            int b = 6*delta/13;
            if (!prime(center-b) || !prime(center+b)) continue;
            cout << "Diagonal offset " << b << " tables " << n << '\n';
            all += n;
            if (b) distinct += n;
            targets.push_back(delta);
        }
        cout << "Prime rows and columns " << chains << " all lines " << all
             << " maximum distinct " << distinct << endl;
    }

    // Visit just the prefixes that can complete the target diagonal sum.
    // An optional output stores references into the six layer dictionaries.
    template<class Visit>
    void recover(int i, int needed, const Visit& visit) {
        if (!i) {
            assert(needed==0);
            visit();
            return;
        }
        for (size_t j=0; j<levels[i].size(); ++j) {
            auto entry = levels[i][j];
            if (i<6 && !inside(*entry,*selected[i+1])) continue;
            if (i<6) {
                const auto& hist = prefixes[i][j];
                auto it = lower_bound(hist.begin(),hist.end(),pair<int,Count>{needed,0});
                if (it==hist.end() || it->first!=needed) continue;
            }
            selected[i]=entry;
            indices[i]=j;
            recover(i-1,needed-shift(*entry,i),visit);
        }
    }

    void witness(const string& file) const {
        ofstream out(file);
        for (int j=6; j>=1; --j) out << "left_" << j << ',';
        out << "center";
        for (int j=1; j<=6; ++j) out << ",right_" << j;
        out << '\n';
        for (int i=0; i<13; ++i) {
            int p = center+(i-6)*step;
            for (int j=6; j>=1; --j) out << p-selected[j]->d[i] << ',';
            out << p;
            for (int j=1; j<=6; ++j) out << ',' << p+selected[j]->d[i];
            out << '\n';
        }
        out.close();
        assert(out);
    }

    void enumerate(const string& example, const string& listing) {
        ofstream data;
        if (!listing.empty()) data.open(listing);
        array<array<set<int>,14>,7> support;
        array<set<size_t>,7> used;
        array<int,8> counts{};
        set<int> cells, extras;
        sort(targets.begin(), targets.end(), [](int a, int b) {
            return abs(a)==abs(b) ? a>b : abs(a)<abs(b);
        });
        for (int delta : targets) {
            int b = 6*delta/13;
            recover(6,delta,[&]() {
                set<int> additions{abs(b)};
                additions.erase(0);
                for (int j=1; j<=6; ++j) additions.insert(selected[j]->k);
                for (int j=1; j<=6; ++j) {
                    auto& c = *selected[j];
                    additions.erase(c.d[6]);
                    used[j].insert(indices[j]);
                    for (int r=0; r<13; ++r) {
                        support[j][r].insert(c.d[r]);
                        cells.insert(center+(r-6)*step+c.d[r]);
                    }
                    support[j][13].insert(c.k);
                    if (data.is_open()) data << indices[j] << (j==6 ? '\n' : ' ');
                }
                extras.insert(additions.begin(),additions.end());
                if (additions.size()==7 && counts[7]==0) witness(example);
                ++counts[additions.size()];
            });
        }
        cout << "Additional pairs by multiplicity";
        for (int n : counts) cout << ' ' << n;
        cout << "\nDistinct entries " << 2*cells.size()+13 << " extra offsets " << extras.size() << '\n';
        for (int j=1; j<=6; ++j) {
            cout << "Layer " << j << " used " << used[j].size() << " possibilities by row, mean";
            for (auto& s : support[j]) cout << ' ' << s.size();
            cout << '\n';
            for (int i=0; i<=13; ++i) {
                const auto& values = support[j][i];
                if (values.size()==1) cout << "Forced " << j << ' ' << i+1 << ' ' << *values.begin() << '\n';
            }
            if (data.is_open()) for (auto id : used[j]) {
                data << "Curve " << j << ' ' << id;
                for (int d : levels[j][id]->d) data << ' ' << d;
                data << '\n';
            }
        }
        if (!listing.empty()) {
            data.close();
            assert(data);
        }
    }
};

int main(int argc, char** argv) {
    assert(argc>=2 && argc<=4);
    int radius = stoi(argv[1]);
    assert(radius>=1 && radius<=limit);
    Search search(radius);
    auto levels = prune(search);
    if (argc>=3 && !levels[6].empty()) {
        // Under this bound a nonzero diagonal displacement cannot equal
        // the displacement of a noncentral column mean.
        for (auto p : levels[1]) assert(13*p->k > 6*radius);
        Diagonals analysis(levels,radius);
        analysis.count();
        analysis.enumerate(argv[2],argc==4 ? argv[3] : "");
    }
}
