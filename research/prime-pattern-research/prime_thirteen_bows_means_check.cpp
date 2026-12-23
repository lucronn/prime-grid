// Replay the prime-mean problem by joining six rows on each side of the middle.
// Build with clang++ -std=c++17 -O3. Pass a radius in integers, or --csv FILE.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <utility>
#include <vector>

using namespace std;
constexpr int first = 14933623, step = 30030, center = first+6*step;
using Table = array<array<int,13>,13>;

bool prime(int n) {
    if (n < 2) return false;
    for (int q = 2; q*q <= n; ++q) if (n%q == 0) return false;
    return true;
}

void verify(const Table& table) {
    set<int> included, averages;
    int peak = 0;
    auto check = [&](int sum) {
        assert(sum%13 == 0 && prime(sum/13));
        averages.insert(sum/13);
    };
    int left = 0, right = 0;
    for (int i = 0; i <= 12; ++i) {
        const auto& row = table[i];
        assert(row[6] == first+step*i);
        int horizontal = 0, vertical = 0;
        for (int j = 0; j <= 12; ++j) {
            assert(prime(row[j]) && included.insert(row[j]).second);
            assert(j == 0 || row[j-1] < row[j]);
            assert(row[j]+row[12-j] == 2*row[6]);
            if (i && i < 12 && j != 6) {
                int bend = table[i+1][j]+table[i-1][j]-2*row[j];
                assert(j < 6 ? bend > 0 : bend < 0);
            }
            horizontal += row[j];
            vertical += table[j][i];
        }
        check(horizontal);
        check(vertical);
        left += row[i];
        right += row[12-i];
        peak = max(peak,row[12]-row[6]);
    }
    check(left);
    check(right);
    int fresh = 0;
    for (int mean : averages) fresh += !included.count(mean);
    assert(peak <= 15014 && averages.size() <= 27);
    cout << "Verified radius=" << peak << " distinct means=" << averages.size()
         << " new primes=" << fresh << " diagonals=" << left/13 << ',' << right/13 << '\n';
}

void read_csv(const char* path) {
    ifstream file(path);
    string header;
    getline(file,header);
    Table table;
    for (auto& row : table) {
        char separator;
        for (int j = 0; j <= 12; ++j) {
            if (j) assert(file >> separator && separator == ',');
            assert(file >> row[j]);
        }
    }
    file >> ws;
    assert(file.eof());
    verify(table);
}

// Work in units of six. Every pair of primes must avoid 2 and 3 on both sides.
using Profile = array<int16_t,13>;
struct Curve {
    Profile d;
    int mean;
};

struct Choice {
    int distance;
    unsigned mask;
};
using Domains = array<vector<Choice>,13>;

Domains offsets(int cap) {
    Domains rows;
    for (int i = 0; i <= 12; ++i) {
        int p = first+i*step;
        assert(prime(p));
        for (int u = 1; u <= cap; ++u)
            if (prime(p-6*u) && prime(p+6*u)) rows[i].push_back({u,0});
        // Position j requires at least j-1 smaller and 6-j larger distances.
        int count = int(rows[i].size());
        for (int r = 0; r < count; ++r)
            for (int j = 1; j <= 6; ++j)
                if (r >= j-1 && count-1-r >= 6-j) rows[i][r].mask |= 1u<<(j-1);
    }
    return rows;
}

struct Half {
    array<int16_t,6> values;
    unsigned mask;
};

template<class Accept>
void extend(const Domains& rows, int direction, int j, int prior, int bound,
            int sum, Half part, const Accept& accept) {
    int remaining = 6-j;
    // The next increment declines by at least one at each further step.
    // Even the largest possible terminal value must stay strictly positive.
    int floor = (remaining*prior+remaining*(remaining+1)/2)/(remaining+1);
    for (auto [v,mask] : rows[6+direction*j]) {
        if (v <= floor) continue;
        if (v > bound) break;
        unsigned shared = part.mask & mask;
        part.values[j-1] = int16_t(v);
        Half next{part.values,shared};
        if (j == 6) accept(sum+v,next);
        else extend(rows,direction,j+1,v,2*v-prior-1,sum+v,next,accept);
    }
}

struct Census {
    uint64_t raw = 0;
    vector<Curve> curves;
    array<vector<int>,6> levels;
};

Census enumerate(const Domains& rows, int cap) {
    Census pool;
    for (Choice at : rows[6]) {
        int middle = at.distance;
        vector<vector<Half>> right(6*cap+1);
        extend(rows,1,1,middle,2*middle-1,0,{{},at.mask},
               [&](int sum,Half h) { right[sum].push_back(h); });
        extend(rows,-1,1,middle,2*middle-1,0,{{},at.mask}, [&](int sum,Half left) {
            // Strict concavity gives each mean strictly below its middle.
            // The six means are strictly ordered, so they too obey the rank masks.
            for (auto [k,possible] : rows[6]) {
                if (k >= middle) break;
                int wanted = 13*k-sum-middle;
                if (wanted <= 0 || wanted > 6*cap) continue;
                for (const Half& other : right[wanted]) {
                    // Within every sum bucket the first offsets are nondecreasing.
                    if (left.values[0]+other.values[0] >= 2*middle) break;
                    ++pool.raw;
                    unsigned common = possible & left.mask & other.mask;
                    if (!common) continue;
                    Curve c{};
                    c.mean = k;
                    c.d[6] = int16_t(middle);
                    for (int j = 1; j <= 6; ++j) {
                        c.d[6-j] = left.values[j-1];
                        c.d[6+j] = other.values[j-1];
                    }
                    int id = int(pool.curves.size());
                    pool.curves.push_back(c);
                    for (int j = 0; j < 6; ++j)
                        if (common & (1u<<j)) pool.levels[j].push_back(id);
                }
            }
        });
    }
    return pool;
}

bool inside(const Profile& x, const Profile& y) {
    for (int i = 0; i <= 12; ++i) if (x[i] >= y[i]) return false;
    return true;
}

// An index over complete curves. A box whose minimum fails even one strict
// coordinate comparison contains no acceptable predecessor.
struct Index {
    struct Box {
        Profile low, high;
        int start, end, left, right;
    };
    const vector<Curve>& data;
    vector<int>& ids;
    vector<Box> tree;

    Index(const vector<Curve>& points, vector<int>& indices) : data(points), ids(indices) {
        if (!ids.empty()) build(0,int(ids.size()));
    }

    int build(int start, int end) {
        int at = int(tree.size());
        Profile lo = data[ids[start]].d, hi = lo;
        for (int i = start+1; i < end; ++i) {
            const auto& d = data[ids[i]].d;
            for (int j = 0; j <= 12; ++j) {
                lo[j] = min(lo[j],d[j]);
                hi[j] = max(hi[j],d[j]);
            }
        }
        tree.push_back({lo,hi,start,end,-1,-1});
        if (end-start > 16) {
            int axis = 0;
            for (int j = 1; j <= 12; ++j)
                if (hi[j]-lo[j] > hi[axis]-lo[axis]) axis = j;
            int mid = (start+end)/2;
            nth_element(ids.begin()+start,ids.begin()+mid,ids.begin()+end,
                        [&](int a,int b) { return data[a].d[axis] < data[b].d[axis]; });
            int left = build(start,mid), right = build(mid,end);
            tree[at].left = left;
            tree[at].right = right;
        }
        return at;
    }

    template<class Accept>
    bool visit(const Profile& target, const Accept& accept, int at = 0) const {
        if (tree.empty()) return false;
        const Box& box = tree[at];
        if (!inside(box.low,target)) return false;
        if (inside(box.high,target)) {
            for (int i = box.start; i < box.end; ++i) if (accept(ids[i])) return true;
            return false;
        }
        if (box.left >= 0)
            return visit(target,accept,box.left) || visit(target,accept,box.right);
        for (int i = box.start; i < box.end; ++i)
            if (inside(data[ids[i]].d,target) && accept(ids[i])) return true;
        return false;
    }
};

bool prune(Census& pool) {
    auto& levels = pool.levels;
    const auto& curves = pool.curves;
    for (int j = 1; j < 6; ++j) {
        Index inside_set(curves,levels[j-1]);
        auto& ids = levels[j];
        ids.erase(remove_if(ids.begin(),ids.end(),[&](int id) {
            return !inside_set.visit(curves[id].d,[](int) { return true; });
        }),ids.end());
        if (ids.empty()) {
            cout << "No full chain. First empty level " << j+1 << '\n';
            return false;
        }
    }
    for (int j = 4; j >= 0; --j) {
        auto& ids = levels[j];
        Index inside_set(curves,ids);
        vector<bool> supported(curves.size());
        for (int outer : levels[j+1]) {
            inside_set.visit(curves[outer].d,[&](int id) {
                supported[id] = true;
                return false;
            });
        }
        ids.erase(remove_if(ids.begin(),ids.end(),[&](int id) {
            return !supported[id];
        }),ids.end());
    }
    int best = 15014;
    for (int id : levels[5]) {
        const auto& d = curves[id].d;
        best = min(best,6*int(*max_element(d.begin(),d.end())));
    }
    cout << "Minimum radius for six prime-mean pairs " << best << ", supported sizes";
    for (const auto& ids : levels) cout << ' ' << ids.size();
    cout << '\n';
    return true;
}

using Count = uint64_t;
using Histogram = vector<pair<int,Count>>;

int change(const Curve& c, int level) {
    return c.d[7+level]-c.d[5-level];
}

// Walk inward from the outside, or outward from the inside, grouping partial
// chains by their end curve and their contribution to the diagonal sum.
vector<Histogram> half_histograms(const Census& pool, int cap, int start, int end) {
    const auto& ids = pool.levels;
    const auto& data = pool.curves;
    vector<Histogram> previous;
    for (int id : ids[start]) previous.push_back({{change(data[id],start),1}});
    int dir = start < end ? 1 : -1;
    for (int j = start+dir; j != end+dir; j += dir) {
        vector<Histogram> next;
        for (int id : ids[j]) {
            vector<Count> totals(8*cap+1);
            const auto& current = data[id];
            int delta = change(current,j);
            for (size_t r = 0; r < previous.size(); ++r) {
                const auto& prior = data[ids[j-dir][r]];
                if (!(dir == 1 ? inside(prior.d,current.d) : inside(current.d,prior.d))) continue;
                for (auto [sum,n] : previous[r]) totals[4*cap+sum+delta] += n;
            }
            Histogram compact;
            for (int k = -4*cap; k <= 4*cap; ++k)
                if (totals[4*cap+k]) compact.emplace_back(k,totals[4*cap+k]);
            next.push_back(std::move(compact));
        }
        previous.swap(next);
    }
    return previous;
}

// Walk every full chain once, independently of the partial-sum histograms.
// Only the middle row can contain a column or diagonal mean, since two
// disjoint rows are separated by at least one full step between centers.
void replay(const Census& pool, int cap, Count total, Count good, Count distinct) {
    const auto& levels = pool.levels;
    auto curve = [&](int j,size_t k) -> const Curve& {
        return pool.curves[levels[j][k]];
    };
    array<vector<vector<size_t>>,5> links;
    for (int j = 0; j < 5; ++j) {
        links[j].resize(levels[j].size());
        for (size_t a = 0; a < levels[j].size(); ++a)
            for (size_t b = 0; b < levels[j+1].size(); ++b)
                if (inside(curve(j,a).d,curve(j+1,b).d)) links[j][a].push_back(b);
    }
    vector<bool> admissible(6*cap+1);
    for (int b = 0; 13*b <= 6*cap; ++b)
        admissible[13*b] = prime(center-6*b) && prime(center+6*b);

    Count seen = 0, valid = 0, nonzero = 0;
    array<Count,8> fresh{};
    array<const Curve*,6> path{};
    array<Curve,6> fixed{};
    auto walk = [&](auto& visit,int j,size_t k,int sum) -> void {
        const Curve& c = curve(j,k);
        path[j] = &c;
        sum += change(c,j);
        if (j < 5) {
            for (size_t next : links[j][k]) visit(visit,j+1,next,sum);
            return;
        }
        ++seen;
        if (!admissible[abs(sum)]) return;
        nonzero += sum != 0;
        auto absent = [&](int offset) {
            for (const Curve* entry : path) if (entry->d[6] == offset) return false;
            return true;
        };
        int added = sum != 0 && absent(abs(sum)/13);
        for (int layer = 0; layer < 6; ++layer) {
            const Curve& current = *path[layer];
            added += absent(current.mean);
            auto& common = fixed[layer];
            if (!valid) common = current;
            if (common.mean != current.mean) common.mean = 0;
            for (int row = 0; row <= 12; ++row)
                if (common.d[row] != current.d[row]) common.d[row] = 0;
        }
        ++fresh[added];
        ++valid;
    };
    for (size_t k = 0; k < levels[0].size(); ++k) walk(walk,0,k,0);
    assert(seen == total && valid == good && nonzero == distinct);
    cout << "Explicit replay " << seen << ", all 14 new " << fresh[7] << '\n';
    for (int n = 0; n <= 7; ++n)
        if (fresh[n]) cout << "New prime means " << 2*n << " layouts " << fresh[n] << '\n';
    for (int layer = 0; layer < 6; ++layer) {
        const auto& c = fixed[layer];
        if (c.mean) cout << "Forced k layer " << layer+1 << " offset " << 6*c.mean << '\n';
        for (int row = 0; row <= 12; ++row)
            if (c.d[row]) cout << "Forced row " << row+1 << " layer " << layer+1
                               << " distance " << 6*c.d[row] << '\n';
    }
}

void diagonals(const Census& pool, int cap) {
    Count bound = 1;
    for (const auto& ids : pool.levels) {
        assert(!ids.empty() && bound <= UINT64_MAX/ids.size());
        bound *= ids.size();
    }
    // The sum of the six differences has magnitude at most 6*cap.
    // Check that no nonzero diagonal displacement can equal a column displacement.
    for (int id : pool.levels[0]) assert(13*pool.curves[id].mean > 6*cap);
    vector<int> shifts{0};
    for (int b = 1; 13*b <= 6*cap; ++b) {
        if (prime(center-6*b) && prime(center+6*b)) {
            shifts.push_back(b);
            shifts.push_back(-b);
        }
    }
    auto early = half_histograms(pool,cap,0,3);
    auto late = half_histograms(pool,cap,5,3);
    Count all = 0;
    vector<Count> passed(shifts.size());
    // Both halves include layer four. Join on it, subtracting its contribution once.
    for (size_t r = 0; r < early.size(); ++r) {
        int common = change(pool.curves[pool.levels[3][r]],3);
        vector<Count> lookup(6*cap+1);
        Count suffix = 0;
        for (auto [sum,n] : late[r]) {
            lookup[3*cap+sum] = n;
            suffix += n;
        }
        for (auto [sum,n] : early[r]) {
            all += n*suffix;
            for (size_t i = 0; i < shifts.size(); ++i) {
                int k = 13*shifts[i]-sum+common;
                if (abs(k) <= 3*cap) passed[i] += n*lookup[3*cap+k];
            }
        }
    }
    Count good = accumulate(passed.begin(),passed.end(),Count(0));
    assert(good <= all && all <= bound);
    cout << "All chains " << all << ", all 28 averages prime " << good
         << ", 27 distinct " << good-passed[0] << '\n';
    for (size_t i = 0; i < shifts.size(); ++i)
        if (passed[i]) cout << "Diagonal displacement " << 6*shifts[i] << ' ' << passed[i] << '\n';
    replay(pool,cap,all,good,good-passed[0]);
}

int main(int argc, char** argv) {
#ifdef NDEBUG
#error Assertions must be enabled.
#endif
    if (argc == 3 && string(argv[1]) == "--csv") {
        read_csv(argv[2]);
        return 0;
    }
    if (argc != 2) return 2;
    int radius = stoi(argv[1]);
    // Focus the finite verification on the proposed optimum and its lower radii.
    if (radius < 1 || radius > 7020) return 2;
    int cap = radius/6;
    auto pool = enumerate(offsets(cap),cap);
    cout << "Prime-mean curves " << pool.raw << ", after rank bounds " << pool.curves.size() << '\n';
    if (prune(pool)) diagonals(pool,cap);
}
