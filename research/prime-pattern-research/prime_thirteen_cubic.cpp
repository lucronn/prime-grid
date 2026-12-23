// Permute within rows. The two diagonals are prescribed in the input.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>
#include <set>

namespace {
constexpr int n = 13;
constexpr int order[] = {0,12,1,11,2,10,3,9,4,8,5,7,6};
using Index = std::array<int,n>;
using Cells = std::array<Index,n>;
using Pool = std::array<std::vector<int>,n>;
using Code = uint64_t;
Cells board;
Pool original;
std::mt19937 randomize;
int tails = 0;

bool locked(int i, int j) { return i==j || i+j==n-1; }

struct Partial {
    int sum;
    Code code;
};

void enumerate(const Pool& pool, const std::vector<int>& rows, int pos,
               int sum, Code code, std::vector<Partial>& out) {
    if (pos==int(rows.size())) {
        out.push_back({sum,code});
        return;
    }
    const int i=rows[pos];
    for (int k=0; k<int(pool[i].size()); ++k) {
        enumerate(pool,rows,pos+1,sum+pool[i][k],code|(Code(k)<<(4*i)),out);
    }
}

struct Entry {
    int a, b, next;
    Code code;
};

constexpr int bins=16384;
int hash_slot(int a, int b) {
    return int((uint32_t(a)*123456789u+uint32_t(b)*2654435761u)>>(32-14));
}

struct Final {
    std::array<int,bins> index;
    std::vector<Entry> left;
    struct Choice { int x,y,z; };
    std::array<std::vector<Choice>,n> choices;
    std::array<std::vector<int>,2> rows;

    // After the first two column totals match, the third follows from the rows.
    bool join(int side, int pos, int a, int b, Code code) {
        if (pos<int(rows[side].size())) {
            const int i=rows[side][pos];
            for (int k=0; k<int(choices[i].size()); ++k) {
                auto v=choices[i][k];
                if (join(side,pos+1,a+v.x,b+v.y,code | (Code(k)<<(4*i)))) return true;
            }
            return false;
        }
        if (!side) {
            auto& head=index[hash_slot(a,b)];
            left.push_back({a,b,head,code});
            head=int(left.size()-1);
        } else {
            for (int p=index[hash_slot(-a,-b)]; p>=0; p=left[p].next) {
                if (left[p].a!=-a || left[p].b!=-b) continue;
                code |= left[p].code;
                for (int i=0; i<n; ++i) {
                    auto v=choices[i][(code>>(4*i))&15];
                    board[i][5]=v.x;
                    board[i][7]=v.y;
                    board[i][6]=v.z;
                }
                return true;
            }
        }
        return false;
    }

    bool solve(Pool pool) {
        ++tails;
        index.fill(-1);
        left.reserve(8000);
        int products[2]={1,1};
        for (int i=0; i<n; ++i) {
            auto& row=pool[i];
            std::sort(row.begin(),row.end());
            do {
                int k=0;
                auto take=[&](int j) {return locked(i,j) ? board[i][j] : row[k++];};
                choices[i].push_back({take(5),take(7),take(6)});
                assert(k==int(row.size()));
            } while (std::next_permutation(row.begin(),row.end()));
            int side=products[0]>products[1];
            products[side]*=int(choices[i].size());
            rows[side].push_back(i);
        }
        join(0,0,0,0,0);
        return join(1,0,0,0,0);
    }
};

// Enumerate a few possible columns early, then every possibility for the
// last five columns. Store one candidate matching column during random sampling.
bool place(int stage, const Pool& pool) {
    if (stage==10) return Final().solve(pool);
    const int j=order[stage];
    int target=0;
    std::vector<int> free;
    for (int i=0; i<n; ++i) {
        if (locked(i,j)) target-=board[i][j];
        else free.push_back(i);
    }
    const bool sample=stage<8;
    if (sample) std::shuffle(free.begin(),free.end(),randomize);
    const int split=sample ? 4 : 5;
    std::vector<Partial> left,right;
    enumerate(pool,{free.begin(),free.begin()+split},0,0,0,left);
    if (sample) std::shuffle(left.begin(),left.end(),randomize);
    std::sort(left.begin(),left.end(),[](auto x,auto y){return x.sum<y.sum;});
    if (sample) {
        right.reserve(30000);
        for (int k=0; k<30000; ++k) {
            Partial part{};
            for (int l=split; l<int(free.size()); ++l) {
                const int i=free[l], pick=int(randomize()%pool[i].size());
                part.code |= Code(pick)<<(4*i);
                part.sum+=pool[i][pick];
            }
            right.push_back(part);
        }
    } else {
        enumerate(pool,{free.begin()+split,free.end()},0,0,0,right);
    }
    for (auto r : right) {
        const int need=target-r.sum;
        auto it=std::lower_bound(left.begin(),left.end(),need,[](auto x,int y){return x.sum<y;});
        for (;it!=left.end() && it->sum==need; ++it) {
            Pool remaining=pool;
            const Code code=r.code|it->code;
            for (int i : free) {
                const int k=(code>>(4*i))&15;
                board[i][j]=pool[i][k];
                remaining[i].erase(remaining[i].begin()+k);
            }
            if (place(stage+1,remaining)) return true;
            if (sample) return false;
        }
    }
    return false;
}
// Coordinates are in steps of six about the central prime. The first
// two entries in each row are the main and opposite diagonals. The
// other eleven are free to move within this row.
constexpr Index outer[] = {
    {-30030, 29250, -28000, -18210, -12015, -6045, -5655, -4995, 5655, 10710, 12015, 19320, 28000},
    {-25025, 25120, -29040, -19410, -15250, -14395, -3605, 3605, 4525, 6930, 18095, 19410, 29040},
    {-20020, 9785, -27734, -24126, -19365, -9001, -8091, -1056, 9001, 17671, 21076, 24126, 27734},
    {-15015, 21645, -29970, -25935, -17160, -9750, -7370, -3315, 7370, 9750, 19305, 20475, 29970},
    {-10010, -1330, -27614, -25341, -20591, -17616, -5461, 5669, 11340, 17616, 20591, 25341, 27406},
    {-5005, 1330, -29904, -24899, -20811, -15939, -7574, 3675, 7574, 15806, 20944, 24899, 29904},
    {5005, -21645, -30005, -20080, -16965, -12610, -5850, -1755, 13390, 18000, 21710, 22880, 27925},
    {10010, 15065, -28540, -26790, -14750, -14715, -14195, -10665, 340, 14195, 14715, 26790, 28540},
    {15015, -15065, -28545, -24860, -24350, -4920, -2820, 2225, 2695, 2820, 24350, 24860, 28595},
    {20020, -25120, -26564, -22441, -16099, -13164, -2199, -2051, 5100, 13164, 16099, 26564, 26691},
    {25025, -9785, -28720, -24430, -17265, -15770, -15240, 3475, 6405, 14550, 15770, 17265, 28720},
    {30030, -29250, -26835, -24405, -10955, -2780, -1715, 1715, 2780, 5330, 5450, 23800, 26835},
};

// Eligible opposite distances collected in the five- and seven-entry searches.
constexpr int candidates[] = {
    21, 50, 60, 120, 340, 561, 654, 689, 690, 819, 920, 1051,
    1056, 1081, 1170, 1295, 1305, 1330, 1455, 1625, 1715, 1744, 2016, 2111,
    2135, 2339, 2701, 2706, 2780, 2820, 2894, 2899, 3069, 3249, 3319, 3536,
    3710, 3765, 3836, 3900, 3955, 4165, 4341, 4481, 4511, 4564, 4785, 4845,
    4914, 4995, 5085, 5104, 5170, 5240, 5270, 5334, 5450, 5541, 5655, 5676,
    5841, 5846, 5925, 5950, 6089, 6150, 6240, 6320, 6399, 6495, 6500, 6509,
    6864, 6930, 6979, 7245, 7304, 7616, 7686, 8060, 8091, 8099, 8140, 8211,
    8271, 8854, 8856, 8960, 9085, 9339, 9785, 9845, 10116, 10170, 10374, 10541,
    10556, 10944, 11151, 11301, 11315, 11425, 11609, 11700, 11711, 11795, 11869, 11920,
    12015, 12195, 12309, 12319, 12390, 12495, 12809, 12950, 12975, 13115, 13380, 13419,
    13684, 14035, 14160, 14396, 14504, 14550, 14715, 14900, 15065, 15246, 15355, 15561,
    15656, 15694, 15770, 15834, 15910, 16055, 16276, 16306, 16484, 16705, 16864, 17160,
    17265, 17406, 17875, 17924, 18019, 18095, 18120, 18256, 18266, 18290, 18886, 19016,
    19326, 19544, 19575, 19580, 19599, 19641, 19716, 19774, 19880, 19900, 19916, 20075,
    20241, 20335, 20406, 20474, 20584, 20629, 20630, 20776, 20829, 20944, 21021, 21064,
    21076, 21095, 21130, 21134, 21185, 21335, 21505, 21575, 21620, 21641, 21645, 21750,
    21774, 21875, 22049, 22225, 22319, 22434, 22446, 22494, 22655, 22660, 22764, 22844,
    22869, 23075, 23106, 23191, 23216, 23321, 23440, 23470, 23479, 23765, 23766, 24035,
    24080, 24090, 24261, 24350, 24380, 24426, 24504, 24555, 24716, 24721, 24786, 24854,
    24860, 24970, 24975, 25099, 25120, 25341, 25355, 25935, 25950, 25960, 26235, 26494,
    26495, 26564, 26650, 26725, 26775, 26949, 27334, 27510, 27776, 27965, 28031, 28160,
    28200, 28340, 28500, 28595, 28605, 28629, 28914, 29124, 29250, 29404, 29420, 29421,
    29480, 29754, 29770, 29956, 29970,
};

using Center = std::array<int,6>;
struct Trio {
    int64_t sum;
    int16_t x,y,z;
};

std::vector<Center> middle_rows() {
    constexpr int64_t target = 91LL*5005*5005;
    std::set<int> used;
    for (const auto& row : outer) for (int v : row) used.insert(std::abs(v));
    std::vector<Trio> triples;
    const int count = int(std::size(candidates));
    triples.reserve(count*(count-1)*(count-2)/6);
    for (int i=0; i<count; ++i) {
        const int64_t a = candidates[i];
        for (int j=i+1; j<count; ++j) {
            const int64_t b = candidates[j];
            for (int k=j+1; k<count; ++k) {
                const int64_t c = candidates[k];
                triples.push_back({a*a+b*b+c*c,int16_t(a),int16_t(b),int16_t(c)});
            }
        }
    }
    std::sort(triples.begin(), triples.end(), [](const auto& a, const auto& b){return a.sum<b.sum;});
    std::vector<Center> results;
    size_t end = triples.size();
    int hits = 0;
    for (const auto& a : triples) {
        if (a.sum*2>=target) break;
        while (end && triples[end-1].sum+a.sum>target) --end;
        for (size_t i=end; i && triples[i-1].sum+a.sum==target; --i) {
            const auto& b = triples[i-1];
            if (a.z>=b.x) continue;
            ++hits;
            Center c{a.x,a.y,a.z,b.x,b.y,b.z};
            if (std::none_of(c.begin(), c.end(), [&](int v){return used.count(v);}))
                results.push_back(c);
        }
    }
    assert(hits==348 && results.size()==178);
    std::sort(results.begin(),results.end());
    return results;
}

void initialize(const Center& center) {
    original = {};
    board = {};
    for (int i=0; i<n; ++i) {
        if (i==6) {
            for (int v : center) {
                original[i].push_back(v);
                original[i].push_back(-v);
            }
        } else {
            const auto& fixed = outer[i-(i>6)];
            board[i][i] = fixed[0];
            board[i][n-1-i] = fixed[1];
            original[i].assign(fixed.begin()+2,fixed.end());
        }
        std::sort(original[i].begin(),original[i].end());
    }
}

void write() {
    std::cout << "[";
    for (int i=0; i<n; ++i) {
        if (i) std::cout << ",";
        std::cout << "[";
        for (int j=0; j<n; ++j) {
            if (j) std::cout << ",";
            std::cout << 15113803+6*board[i][j];
        }
        std::cout << "]";
    }
    std::cout << "]";
}
} // namespace

int main() {
    int found = 0, attempts = 0, worst = 0;
    std::cout << "[\n";
    for (auto center : middle_rows()) {
        initialize(center);
        randomize.seed(20261223);
        int trial = 1;
        while (trial<=40 && !place(0,original)) ++trial;
        if (trial>40) {
            std::cerr << "Unresolved center";
            for (int v : center) std::cerr << " " << v;
            std::cerr << "\n";
            continue;
        }
        attempts += trial;
        worst = std::max(worst,trial);
        if (found++) std::cout << ",\n";
        write();
    }
    std::cout << "\n]\n";
    std::cerr << "Squares, successful trial indices summed, maximum, final joins "
              << found << " " << attempts << " " << worst << " " << tails << "\n";
    return found==178 ? 0 : 1;
}
