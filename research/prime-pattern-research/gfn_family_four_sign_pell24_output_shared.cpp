// Exact signed-box ranks on five rebased output tails.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <set>
#include <string_view>
#include <vector>

#ifdef NDEBUG
#error Enable all checks
#endif

namespace {
using I = std::int64_t;
using Row = std::array<int,5>;
using Coefficients = std::array<int,6>;
constexpr int M = 1<<18;
constexpr Row fields{2070,2067,2049,2015,2010};
constexpr Coefficients offsets{2105,2102,2097,2090,2084,2081};
using Indices = std::vector<int>;

I dot(const Row& x, const Row& y) {
    I total = 0;
    for (int i = 0; i < 5; ++i) total += I(x[i])*y[i];
    return total;
}

int gcd(const Row& x) {
    int g = 0;
    for (int a : x) g = std::gcd(g,a);
    return g;
}

// Small integer rank tests. Normalize after each elimination step.
// Only short words (squared norm at most five) enter this basis.
struct Basis {
    std::array<Row,5> pivot{};
    int rank = 0;
    bool add(Row x) {
        for (int i = 0; i < 5; ++i) {
            if (!x[i]) continue;
            const Row& y = pivot[i];
            if (!y[i]) {
                int g = gcd(x);
                for (int& a : x) a /= g;
                pivot[i] = x;
                ++rank;
                return true;
            }
            for (int j = 4; j >= i; --j) x[j] = x[j]*y[i]-y[j]*x[i];
        }
        return false;
    }
};

struct Normal {
    Row h;
    int support;
};

struct Dictionary {
    std::vector<Row> words;
    Indices units;
    std::vector<Normal> normals;
    Dictionary() {
        for (int code = 0; code < 3125; ++code) {
            Row word{};
            int mask = code, mass = 0;
            for (int& v : word) {
                v = mask%5-2;
                mask /= 5;
                mass += std::abs(v);
            }
            if (mass > 3 || gcd(word)!=1 || word < Row{}) continue;
            words.push_back(word);
        }
        // Prefer unit inputs to arbitrary new preparations when both
        // extend the same kernel basis. Then prefer short pairs.
        auto price=[](const Row& x) {
            int mass=0;
            for (int a : x) mass+=std::abs(a);
            return mass;
        };
        std::stable_sort(words.begin(),words.end(),[&](const Row& a, const Row& b) {
            return price(a)<price(b);
        });
        for (int i=0; i<int(words.size()); ++i)
            if (price(words[i])==1) units.push_back(i);
        assert(words.size()==105 && units.size()==5);
        Row h{};
        enumerate(h,0,0,625);
        std::array<int,6> counts{};
        for (const auto& n : normals) ++counts[n.support];
        assert((counts==std::array<int,6>{0,0,60,760,10200,103216}));
        // A rank-three span can be detected using two normals of
        // support at most four. Dense normals can only add a first cut.
        std::stable_partition(normals.begin(),normals.end(),
                              [](const Normal& n){return n.support<5;});
    }

    // Orthogonal complements of four independent words have primitive
    // normals of Euclidean length <= 25 by the Gram determinant bound.
    void enumerate(Row& h, int at, int lower, int budget) {
        if (at < 5) {
            for (int x=lower; (5-at)*x*x<=budget; ++x) {
                h[at] = x;
                enumerate(h,at+1,x,budget-x*x);
            }
            return;
        }
        if (!h[3] || gcd(h)!=1) return;
        Basis basis;
        for (const Row& word : words)
            if (!dot(word,h) && basis.add(word) && basis.rank==4) break;
        if (basis.rank != 4) return;
        const int support = 5-int(std::count(h.begin(),h.end(),0));
        do {
            for (int signs=0; signs<(1<<(support-1)); ++signs) {
                Row signed_h=h;
                int i=0;
                for (int& x : signed_h) {
                    if (x && (signs & (1<<i++))) x=-x;
                }
                normals.push_back({signed_h,support});
            }
        } while(std::next_permutation(h.begin(),h.end()));
    }
};

I inverse(I a, I p) {
    a=(a%p+p)%p;
    I answer=1;
    for (I e=p-2; e; e>>=1,a=a*a%p)
        if (e&1) answer=answer*a%p;
    assert(answer>0);
    return answer;
}

Row target(const Coefficients& v, int field, int pivot) {
    I p = 2*I(M)*field+1;
    Row row{};
    int j=0;
    for (int i=0; i<6; ++i) {
        if (i == pivot) continue;
        I weight = v[i]*(offsets[i]-offsets[pivot]);
        I den = I(M)*(offsets[i]-field);
        row[j++] = int((weight*inverse(den,p)%p+p)%p);
    }
    return row;
}

struct Hit {
    Row normal;
    int heads;
};

// Return one witness in the form of a lead index and tail-word indices.
// Index 0 means L, 2i+1 and 2i+2 encode L + v_i and L - v_i.
struct Answer {
    int head;
    Indices terms;
    int cuts() const { return 5-int(terms.size()); }
};

Indices two_words(const Dictionary& dic, Row wanted, I p) {
    for (int i=0; i<105; ++i) {
        const Row& a = dic.words[i];
        if (!a[0]) continue;
        for (int j=0; j<105; ++j) {
            const Row& b = dic.words[j];
            int k = 1;
            while (k<5 && a[0]*b[k]==a[k]*b[0]) ++k;
            if (k==5) continue;
            int det = a[0]*b[k]-a[k]*b[0];
            I x = I(wanted[0])*b[k]-I(wanted[k])*b[0];
            I y = I(wanted[k])*a[0]-I(wanted[0])*a[k];
            bool valid = true;
            for (int l=1;l<5 && valid;++l)
                valid = (I(det)*wanted[l]-a[l]*x-b[l]*y)%p==0;
            if (valid) return {i,j};
        }
    }
    return {};
}

Indices common_words(const Dictionary& dic, const Row& a, const Row& b, int needed) {
    Indices result;
    Basis basis;
    for (int i=0; i<105; ++i) {
        const Row& x = dic.words[i];
        if (!dot(x,a) && !dot(x,b) && basis.add(x)) result.push_back(i);
        if (basis.rank==needed) break;
    }
    return result;
}

Answer classify(const Dictionary& dic, const Row& row, I p) {
    for (int x:row) assert(x && x!=1 && x!=p-1);
    std::vector<Hit> hits;
    int heads4 = 0;
    Answer best{0,dic.units};
    for (const auto& normal : dic.normals) {
        if (normal.support==5 && best.cuts()) break;
        const Row& h = normal.h;
        I delta = dot(h,row)%p;
        if (delta < -p/2) delta+=p;
        if (delta > p/2) delta-=p;
        if (std::abs(delta)>25) continue;
        int heads = delta==0;
        for (int j=0;j<5;++j) {
            if (delta==h[j]) heads |= 1<<(2*j+1);
            if (delta==-h[j]) heads |= 1<<(2*j+2);
        }
        if (!heads) continue;
        if (!best.cuts()) {
            best = {__builtin_ctz(unsigned(heads)),common_words(dic,h,Row{},4)};
            assert(best.cuts()==1);
        }
        if (normal.support==5) continue;
        for (const auto& hit : hits) {
            const int common = hit.heads & heads & ~heads4;
            if (!common) continue;
            Indices words = common_words(dic,h,hit.normal,3);
            if (words.size()!=3) continue;
            heads4 |= common;
            if (best.cuts()<2) best = {__builtin_ctz(unsigned(common)),words};
            for (int mask=common; mask; mask &= mask-1) {
                const int head = __builtin_ctz(unsigned(mask));
                Row wanted=row;
                if (head) wanted[(head-1)/2] -= head%2 ? 1 : -1;
                auto pair = two_words(dic,wanted,p);
                if (!pair.empty()) return {head,pair};
            }
        }
        hits.push_back({h,heads});
    }
    return best;
}

// Reconstruct all six coefficients using the original integer cofactors
// (reduced in the field), without relying on the small-ratio formula.
// Solve A^T w = target with the head and the short words as the columns.
void replay(const Dictionary& dic, const Coefficients& v, int field, int pivot,
            const Answer& answer) {
    const I p = 2*I(M)*field+1;
    std::array<I,6> c{};
    for (int i=0; i<6; ++i) {
        c[i]=1;
        for (int j=0; j<6; ++j)
            if (j!=i) c[i] = c[i]*(2*I(M)*offsets[j]+1)%p;
    }
    I head = M*c[pivot]%p;
    std::array<std::array<I,7>,6> equations{};
    const int n = 1+int(answer.terms.size());
    equations[0][0]=1;
    equations[0][n]=head;
    if (answer.head)
        equations[1+(answer.head-1)/2][0] = answer.head%2 ? 1 : -1;
    int k=0;
    for (int i=0; i<6; ++i) {
        if (i==pivot) continue;
        auto& row = equations[k+1];
        row[n] = v[i]*(c[pivot]-c[i])%p;
        for (int j=1; j<n; ++j) row[j]=dic.words[answer.terms[j-1]][k];
        ++k;
    }
    auto matrix = equations;
    for (int j=0; j<n; ++j) {
        int selected=j;
        while (selected<6 && !matrix[selected][j]) ++selected;
        assert(selected<6);
        std::swap(matrix[selected],matrix[j]);
        I scale = inverse(matrix[j][j],p);
        for (int l=j; l<=n; ++l) matrix[j][l] = matrix[j][l]*scale%p;
        for (int i=0; i<6; ++i) {
            if (i==j) continue;
            const I factor=matrix[i][j];
            for (int l=j; l<=n; ++l)
                matrix[i][l] = (matrix[i][l]-factor*matrix[j][l])%p;
        }
    }
    for (const auto& row : equations) {
        I value=0;
        for (int j=0; j<n; ++j) {
            assert(matrix[j][n]!=0);
            value += row[j]*matrix[j][n];
        }
        assert((value-row[n])%p==0);
    }
}

int disjoint(const Row& row, I p) {
    // A mask records the coordinates consumed by a single legal group.
    // On five coordinates, at most two groups have more than one term.
    int best=0;
    std::vector<int> groups;
    for (int i=0; i<5; ++i) {
        const I a=std::min<I>(row[i],p-row[i]);
        for (int j=i+1; j<5; ++j) {
            const I b=std::min<I>(row[j],p-row[j]);
            int pair=(1<<i)|(1<<j);
            if (a==b || a==2*b || b==2*a || a+2*b==p || b+2*a==p)
                groups.push_back(pair);
            if (a!=b) continue;
            for (int k=j+1; k<5; ++k) {
                if (std::min<I>(row[k],p-row[k])==a)
                    groups.push_back(pair|(1<<k));
            }
        }
    }
    for (int g : groups) {
        best=std::max(best,__builtin_popcount(unsigned(g))-1);
        for (int h : groups)
            if (!(g&h)) best=std::max(best,__builtin_popcount(unsigned(g|h))-2);
    }
    return best;
}

struct Statistics {
    std::array<int,4> rows{};
    std::array<int,16> totals{};
    int improved=0, shifted=0, settings=0;
    bool witnesses=false;
    Coefficients smallest{};
    int least_sum=2616;
    Row check(const Dictionary& dic, const Coefficients& v, int base) {
        Row best{}, pivots{}, prepared{};
        std::array<Answer,5> solution{};
        int raw=0, hybrid=0;
        for (int i=0; i<5; ++i) {
            int plain=0;
            const I p = 2*I(M)*fields[i]+1;
            for (int h=0; h<6; ++h) {
                const Row wanted=target(v,fields[i],h);
                Answer answer=classify(dic,wanted,p);
                replay(dic,v,fields[i],h,answer);
                const int before=disjoint(wanted,p);
                int cuts=answer.cuts();
                assert(before<=cuts && cuts<=3);
                ++rows[cuts];
                improved += cuts>before;
                shifted += answer.head!=0;
                const int groups=(answer.head!=0)+int(std::count_if(
                    answer.terms.begin(),answer.terms.end(),[](int j){return j>=5;}));
                if (!h || cuts>best[i] || (cuts==best[i] && groups<prepared[i])) {
                    prepared[i]=groups;
                    best[i]=cuts;
                    solution[i]=answer;
                    pivots[i]=h;
                }
                plain=std::max(plain,before);
            }
            raw+=plain;
            hybrid+=best[i]==3 ? 3 : plain;
        }
        int total=std::accumulate(best.begin(),best.end(),0);
        if (base==7) assert(raw==7);
        if (base==6) assert(raw<6 && hybrid==6);
        ++settings;
        ++totals[total];
        if (base && total>base) {
            const int sum=std::accumulate(v.begin(),v.end(),0);
            if (sum<least_sum || (sum==least_sum && v<smallest)) {
                least_sum=sum;
                smallest=v;
            }
            // One representative optimal schedule per improved setting.
            // Each field gives its pivot, leading shift and tail count,
            // then the five small coefficients of each tail word.
            if (witnesses) {
                for (int x : v) std::cout << x << ' ';
                for (int i=0; i<5; ++i) {
                    const auto& a=solution[i];
                    std::cout << pivots[i] << ' ' << a.head << ' ' << a.terms.size();
                    for (int index : a.terms)
                        for (int x : dic.words[index]) std::cout << ' ' << x;
                    std::cout << (i==4 ? '\n' : ' ');
                }
            }
        }
        return best;
    }

    void report() const {
        if (least_sum<=2615) {
            std::cout << "Smallest improved sum " << least_sum << " vector";
            for (int x : smallest) std::cout << ' ' << x;
            std::cout << '\n';
        }
        std::cout << "Settings " << settings << ", row cut histogram";
        for (int x : rows) std::cout << ' ' << x;
        std::cout << "\nImproved fixed pivots " << improved
                  << ", selected shifted heads " << shifted << '\n';
        for (int i=0; i<16; ++i)
            if (totals[i]) std::cout << "Cuts " << i << " count " << totals[i] << '\n';
    }
};

// Test whether a field can save one product at any pivot.
// Work in fractions of a full turn, truncated to 32 bits. The signed
// normal has length <=25, so its absolute sum is <=55 and a shift
// costs at most 25*2^32/p units. Tolerance 160 covers both errors.
bool saves(const Dictionary& dic, const Coefficients& x, int field) {
    using U=std::uint32_t;
    const I p=2*I(M)*field+1;
    for (int h=0; h<6; ++h) {
        const Row row=target(x,field,h);
        std::array<U,5> scaled{};
        for (int i=0; i<5; ++i) scaled[i]=U((I(row[i])<<32)/p);
        for (const auto& normal : dic.normals) {
            const auto& a=normal.h;
            U sum=0;
            for (int i=0; i<5; ++i) sum+=U(a[i])*scaled[i];
            if (sum+160U>320U) continue;
            I d=dot(a,row)%p;
            if (d>p/2) d-=p;
            if (d< -p/2) d+=p;
            if (!d) return true;
            for (int v : a) if (std::abs(d)==std::abs(v)) return true;
        }
    }
    return false;
}

void verify_joins(const Dictionary& dic, bool direct) {
    // The only double three-product case has no savings elsewhere.
    const Coefficients double_row{836,816,324,230,51,44};
    std::set<Coefficients> seen;
    Statistics controls;
    std::array<int,4> passed{};
    Coefficients v{};
    int mask=0;
    while (std::cin>>v[0]) {
        for (int i=1; i<6; ++i) std::cin>>v[i];
        std::cin>>mask;
        assert(std::cin && mask>0 && mask<32 && __builtin_popcount(unsigned(mask))==2);
        assert(seen.insert(v).second && *std::min_element(v.begin(),v.end())>0);
        assert(std::accumulate(v.begin(),v.end(),0)<=2615);
        ++passed[0];
        int cuts=0;
        for (int i=4; i>=0; --i) {
            if (mask&(1<<i)) continue;
            bool hit=false;
            if (direct) {
                for (int h=0; h<6 && !hit; ++h) {
                    const I p=2*I(M)*fields[i]+1;
                    const Answer answer=classify(dic,target(v,fields[i],h),p);
                    replay(dic,v,fields[i],h,answer);
                    assert(answer.cuts()<2);
                    hit=answer.cuts()==1;
                }
            } else {
                hit=saves(dic,v,fields[i]);
            }
            if (!hit) break;
            ++passed[++cuts];
        }
        if (cuts==2 || v==double_row) {
            Row best=controls.check(dic,v,0);
            if (v==double_row) assert((best==Row{3,3,0,0,0}));
            else {
                assert(std::accumulate(best.begin(),best.end(),0)==7);
                std::cout << "Last field misses";
                for (int x : v) std::cout << ' ' << x;
                std::cout << " cuts";
                for (int x : best) std::cout << ' ' << x;
                std::cout << '\n';
            }
        }
    }
    assert(std::cin.eof() && seen.count(double_row));
    std::cout << "At least one saving in each remaining field";
    for (int n : passed) std::cout << ' ' << n;
    std::cout << '\n';
    assert((passed==std::array<int,4>{11856,133,7,0}));
}

// Print the 5 by 6 table of minimum product counts, field first.
// Solve every winning representation back on the original cofactors.
void pivot_costs(const Dictionary& dic) {
    Coefficients values{};
    while (std::cin >> values[0]) {
        for (int i=1; i<6; ++i) std::cin >> values[i];
        assert(std::cin && *std::min_element(values.begin(),values.end())>0);
        assert(std::accumulate(values.begin(),values.end(),0)<=2615);
        for (int value : values) std::cout << value << ' ';
        for (int field : fields) {
            const I p=2*I(M)*field+1;
            for (int h=0; h<6; ++h) {
                const Row wanted=target(values,field,h);
                Answer answer=classify(dic,wanted,p);
                replay(dic,values,field,h,answer);
                assert(answer.cuts()>=disjoint(wanted,p));
                std::cout << 6-answer.cuts();
            }
            std::cout << (field==fields.back() ? '\n' : ' ');
        }
    }
    assert(std::cin.eof() && std::cout);
}

// Each row here has two destinations with disjoint length-four
// schedules and at least one more under the general overlap test.
void verify_pairs(const Dictionary& dic) {
    Statistics stats;
    int disjoint_triples=0;
    std::set<Coefficients> seen;
    Coefficients v{};
    while (std::cin>>v[0]) {
        for (int i=1; i<6; ++i) std::cin>>v[i];
        assert(std::cin && seen.insert(v).second && *std::min_element(v.begin(),v.end())>0);
        assert(std::accumulate(v.begin(),v.end(),0)<=2615);
        Row best=stats.check(dic,v,0);
        assert(std::count_if(best.begin(),best.end(),[](int n){return n>=2;})>=3);
        int rows=0;
        for (int field : fields) {
            for (int h=0; h<6; ++h) {
                if (disjoint(target(v,field,h),2*I(M)*field+1)>=2) {
                    ++rows;
                    break;
                }
            }
        }
        assert(rows>=2);
        disjoint_triples+=rows>=3;
        assert(std::accumulate(best.begin(),best.end(),0)<=7);
    }
    assert(stats.totals[6]==313 && stats.totals[7]==23);
    stats.report();
    std::cout << "Three disjoint destinations " << disjoint_triples << '\n';
    assert(std::cin.eof() && seen.size()==336 && disjoint_triples==54);
}
} // namespace

int main(int argc, char** argv) {
    const bool witnesses = argc==2 && std::string_view(argv[1])=="--witnesses";
    const bool extra = witnesses || (argc==2 && std::string_view(argv[1])=="--three");
    const std::string_view option=argc==2 ? argv[1] : "";
    if (option=="--pivots") {
        pivot_costs(Dictionary{});
        return 0;
    }
    if (option=="--pairs") {
        verify_pairs(Dictionary{});
        return 0;
    }
    if (option=="--joined" || option=="--joined-direct") {
        verify_joins(Dictionary{},option=="--joined-direct");
        return 0;
    }
    if (!extra && argc!=1) return 2;
    Dictionary dic;
    Statistics stats;
    stats.witnesses=witnesses;
    std::set<Coefficients> seen;
    Coefficients v{};
    while (std::cin >> v[0]) {
        for (int i=1; i<6; ++i) {
            std::cin >> v[i];
            assert(std::cin);
        }
        assert(*std::min_element(v.begin(),v.end())>0);
        const int sum=std::accumulate(v.begin(),v.end(),0);
        assert(sum<=2615 && seen.insert(v).second);
        if (extra) {
            stats.check(dic,v,6);
        } else {
            assert(std::accumulate(v.begin(),v.end(),0,[](int x,int y){return std::gcd(x,y);})==1);
            for (int k=1; k*sum<=2615; ++k) {
                auto x=v;
                for (int& a : x) a*=k;
                stats.check(dic,x,7);
            }
        }
    }
    assert(std::cin.eof());
    if (!witnesses) stats.report();
    if (extra) {
        assert(seen.size()==2887 && stats.totals[6]==2859 && stats.totals[7]==28);
        assert((stats.rows==std::array<int,4>{60463,23042,217,2888}));
    } else {
        assert(seen.size()==151 && stats.settings==193 && stats.totals[7]==193);
        assert((stats.rows==std::array<int,4>{4081,1321,385,3}));
    }
    Statistics controls;
    assert((controls.check(dic,{836,816,324,230,51,44},0)==Row{3,3,0,0,0}));
    assert((controls.check(dic,{835,816,324,230,51,44},0)==Row{3,2,0,0,0}));
    assert((controls.check(dic,{836,816,324,229,51,44},0)==Row{2,2,0,0,0}));
    auto lower=controls.check(dic,{19,115,198,40,55,44},0);
    auto upper=controls.check(dic,{21,115,198,40,55,44},0);
    assert(std::accumulate(lower.begin(),lower.end(),0)==6);
    assert(std::accumulate(upper.begin(),upper.end(),0)==6);
    if (!witnesses) std::cout << "Five controls passed\n";
}
