// Exact joins of one three-product row and a second row of length <= 4.
// Read multiplier seeds and their field masks from output_three --seeds.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <map>
#include <numeric>
#include <set>
#include <string_view>
#include <tuple>
#include <functional>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error Enable arithmetic and census checks
#endif

namespace {
using I = std::int64_t;
using U = std::uint32_t;
using Row = std::array<int,5>;
using Vector = std::array<int,6>;
constexpr int limit=2615, M=1<<18;
constexpr Row fields{2070,2067,2049,2015,2010};
constexpr Vector t{2105,2102,2097,2090,2084,2081};

I dot(const Row& a, const Row& b) {
    I value=0;
    for (int i=0; i<5; ++i) value += I(a[i])*b[i];
    return value;
}

I inverse(I x, I p) {
    I answer=1;
    for (I e=p-2, a=(x%p+p)%p; e; e>>=1, a=a*a%p)
        if (e&1) answer=answer*a%p;
    assert((answer*(x%p)-1)%p==0);
    return answer;
}

Row primitive(Row row) {
    int g=0;
    for (int x : row) g=std::gcd(g,x);
    if (!g) return row;
    if (row<Row{}) g=-g;
    for (int& x : row) x/=g;
    return row;
}

int det(const Row& x, const Row& y, const Row& z, int a, int b, int c) {
    return x[a]*(y[b]*z[c]-y[c]*z[b])
          +x[b]*(y[c]*z[a]-y[a]*z[c])
          +x[c]*(y[a]*z[b]-y[b]*z[a]);
}

using Pair = std::pair<Row,Row>;

// The skew matrix of signed complementary minors annihilates all
// three words. Its row at slot zero omits the free coefficient.
// If that row vanishes, both equations are independent of it.
Pair equations(const Row& x, const Row& y, const Row& z) {
    std::array<Row,5> normals{};
    for (int i=0; i<5; ++i) {
        if (!x[i] && !y[i] && !z[i]) return {};
        for (int j=0; j<i; ++j) {
            int slots[3]{}, n=0;
            for (int k=0; k<5; ++k)
                if (k!=i && k!=j) slots[n++]=k;
            int d=det(x,y,z,slots[0],slots[1],slots[2]);
            normals[i][j]=((i+j)&1) ? -d : d;
            normals[j][i]=-normals[i][j];
        }
    }
    for (auto& a : normals) a=primitive(a);
    const bool fixed = normals[0]==Row{};
    Row first=normals[0], second{};
    for (const Row& a : normals) {
        if (a==Row{}) continue;
        assert(!dot(a,x) && !dot(a,y) && !dot(a,z));
        if (fixed && (first==Row{} || a<first)) first=a;
    }
    if (first==Row{}) return {};
    for (const Row& a : normals)
        if (a!=Row{} && a!=first && (second==Row{} || a<second)) second=a;
    assert(second!=Row{} && !first[0] && (fixed == !second[0]));
    return {first,second};
}

struct Pattern {
    Row first;
    std::vector<Row> seconds;
};

std::vector<Pattern> dictionary() {
    std::vector<Row> words;
    for (int code=0; code<3125; ++code) {
        Row word{};
        int digits=code, mass=0;
        for (int& x : word) {
            x=digits%5-2;
            mass+=std::abs(x);
            digits/=5;
        }
        if (mass && mass<=3 && primitive(word)==word) words.push_back(word);
    }
    assert(words.size()==105);
    std::map<Row,std::set<Row>> table;
    for (int i=0; i<105; ++i) for (int j=0; j<i; ++j) for (int k=0; k<j; ++k) {
        auto [a,b]=equations(words[i],words[j],words[k]);
        if (a!=Row{}) table[a].insert(b);
    }
    std::vector<Pattern> result;
    int lines=0, planes=0;
    for (const auto& [a,bs] : table) {
        assert(dot(a,a)<=125);
        for (const Row& b : bs) {
            assert(dot(b,b)<=125);
            if (b[0]) ++lines;
            else ++planes;
        }
        result.push_back({a,{bs.begin(),bs.end()}});
    }
    assert(lines==27688 && planes==412 && result.size()==1036);
    return result;
}

// Independent table supplied by output_spaces.py. Its second normal
// comes from a short certificate rather than lexicographic order.
std::vector<Pattern> read_table(const char* path) {
    std::ifstream file(path);
    std::map<Row,std::set<Row>> table;
    Row a{}, b{};
    int count=0;
    while (file>>a[1]>>a[2]>>a[3]>>a[4]) {
        for (int& x : b) file>>x;
        assert(file && a==primitive(a) && b==primitive(b));
        for (int x : a) assert(std::abs(x)<=4);
        assert(dot(b,b)<=125);
        assert(table[a].insert(b).second);
        ++count;
    }
    assert(file.eof() && count==28100 && table.size()==1036);
    std::vector<Pattern> result;
    for (const auto& [key,rows] : table)
        result.push_back({key,{rows.begin(),rows.end()}});
    return result;
}

struct Field {
    int index, pivot, free;
    I p;
    Row slots{}, weights{};
    std::array<I,12> reciprocals{};
    Field(int f, int h, int missing, bool control) :
        index(f), pivot(h), free(missing), p(2*I(M)*fields[f]+1) {
        // When the free slot is the pivot the entire row is fixed.
        // Isolate the first tail, then insist on its given value.
        slots[0]=missing;
        if (h==missing) slots[0]=control ? 5-int(h==5) : int(h==0);
        int at=1;
        for (int i=0; i<6; ++i)
            if (i!=h && i!=slots[0]) slots[at++]=i;
        assert(at==5);
        if (control) std::reverse(slots.begin()+1,slots.end());
        auto cofactor=[&](int skip) {
            I value=1;
            for (int j=0; j<6; ++j)
                if (j!=skip) value=value*(2*I(M)*t[j]+1)%p;
            return value;
        };
        for (int j=0; j<5; ++j) {
            const int i=slots[j];
            if (control) {
                I head=cofactor(h), ratio=inverse(M*head,p);
                weights[j]=int(((head-cofactor(i))*ratio%p+p)%p);
            } else {
                I den=I(M)*(t[i]-fields[f]);
                weights[j]=int(((t[i]-t[h])*inverse(den,p)%p+p)%p);
            }
        }
        for (int j=1; j<=11; ++j) reciprocals[j]=inverse(I(j)*weights[0],p);
    }
};

struct Results {
    int all=0;
    std::array<int,limit+1> at{};
    std::vector<int> touched;
    void record(int x, int f) {
        if (!x) all |= 1<<f;
        else {
            if (!at[x]) touched.push_back(x);
            at[x] |= 1<<f;
        }
    }
    void clear() {
        all=0;
        for (int x : touched) at[x]=0;
        touched.clear();
    }
};

struct Search {
    const std::vector<Pattern> table;
    std::array<std::vector<Field>,6> destinations;
    explicit Search(const char* path) : table(path ? read_table(path) : dictionary()) {
        for (int missing=0; missing<6; ++missing)
            for (int f=0; f<5; ++f)
                for (int h=0; h<6; ++h)
                    destinations[missing].emplace_back(f,h,missing,path!=nullptr);
    }

    // Direct all-integer control. Reverse the slot ordering, evaluate
    // the full cofactor ratios and explicitly subtract each allowed head.
    void verify(const Vector& v, int budget, const Field& field, Results& found) {
        const I p=field.p;
        Row z{};
        const auto& slots=field.slots;
        const bool variable=field.free!=field.pivot;
        for (int i=0; i<5; ++i)
            z[i]=int(I(v[slots[i]])*field.weights[i]%p);
        for (const auto& entry : table) {
            const I d=dot(entry.first,z)%p;
            if (std::abs(d)>4 && std::abs(d)<p-4) continue;
            for (int head=-5; head<=5; ++head) {
                Row residual=z;
                if (head) residual[std::abs(head)-1]-=head>0 ? 1 : -1;
                if (dot(entry.first,residual)%p) continue;
                for (const Row& b : entry.seconds) {
                    const I rhs=-dot(b,residual)%p;
                    if (!variable || !b[0]) {
                        if (!rhs) {
                            found.record(0,field.index);
                            return;
                        }
                    } else {
                        I value=rhs*field.reciprocals[b[0]]%p;
                        if (value<0) value+=p;
                        if (value>=1 && value<=budget) found.record(int(value),field.index);
                    }
                }
            }
        }
    }

    void test(const Vector& v, int budget, const Field& field, Results& found) {
        const I p=field.p;
        Row z{};
        std::array<U,5> scaled{};
        for (int j=1; j<5; ++j) {
            z[j]=int(I(v[field.slots[j]])*field.weights[j]%p);
            scaled[j]=U((I(z[j])<<32)/p);
        }
        for (const auto& entry : table) {
            const Row& a=entry.first;
            // Modulo 2^32, each coordinate rounding costs less than
            // one unit. A permitted shift adds at most 11*2^32/p.
            U sum=0;
            for (int i=1; i<5; ++i) sum+=U(a[i])*scaled[i];
            if (sum+80U>160U) continue;
            I d=dot(a,z)%p;
            if (d>p/2) d-=p;
            if (d< -p/2) d+=p;
            if (std::abs(d)>11) continue;
            for (const auto& b : entry.seconds) {
                I bias=dot(b,z)%p;
                auto complete=[&](int shift) {
                    if (!b[0]) {
                        if ((bias-shift)%p==0) found.record(0,field.index);
                        return;
                    }
                    int value=int((shift-bias)*field.reciprocals[b[0]]%p);
                    if (value<0) value+=int(p);
                    if (field.free==field.pivot) {
                        if (value!=v[field.slots[0]]) return;
                        value=0;
                    } else if (!value || value>budget) return;
                    found.record(value,field.index);
                };
                if (!d) complete(0);
                for (int i=0; i<5; ++i) {
                    if (a[i]==d) complete(b[i]);
                    if (-a[i]==d) complete(-b[i]);
                }
                if (found.all & (1<<field.index)) return;
            }
        }
    }
};

// Choose an equation with smallest support when no multiplier is
// missing. The five rows of the skew matrix span all rays obtained
// by forcing one coordinate to zero in the normal plane.
std::vector<Pattern> adaptive(const std::vector<Pattern>& table) {
    auto key=[](const Row& a) {
        int mass=0, support=0;
        for (int x : a) {
            mass+=std::abs(x);
            support+=x!=0;
        }
        return std::make_tuple(support,mass,a[0]==0,a);
    };
    std::map<Row,std::vector<Row>> by_first;
    for (const auto& entry : table) {
        const Row& a=entry.first;
        for (const auto& b : entry.seconds) {
            Row first=a;
            for (int i=0; i<5; ++i) {
                Row x{};
                for (int j=0; j<5; ++j) x[j]=b[i]*a[j]-a[i]*b[j];
                x=primitive(x);
                if (x!=Row{} && key(x)<key(first)) first=x;
            }
            by_first[first].push_back(first==a ? b : a);
        }
    }
    std::vector<Pattern> result;
    for (auto& [a,bs] : by_first) {
        for (int x : a) assert(std::abs(x)<=2);
        result.push_back({a,std::move(bs)});
    }
    assert(result.size()==332);
    return result;
}

bool four(const Field& field, const std::vector<Pattern>& table, const Vector& v) {
    const I p=field.p;
    Row z{};
    std::array<U,5> scaled{};
    for (int i=0; i<5; ++i) {
        z[i]=int(I(v[field.slots[i]])*field.weights[i]%p);
        scaled[i]=U((I(z[i])<<32)/p);
    }
    // With five entries bounded by 2 the rounding error is below
    // ten units. The leading shift contributes less than nine.
    for (const auto& entry : table) {
        const Row& a=entry.first;
        U sum=0;
        for (int j=0; j<5; ++j) sum+=U(a[j])*scaled[j];
        if (sum+20U>40U) continue;
        I d=dot(a,z)%p;
        if (d>p/2) d-=p;
        if (d< -p/2) d+=p;
        if (std::abs(d)>2) continue;
        for (const auto& b : entry.seconds) {
            I second=dot(b,z)%p;
            if (second>p/2) second-=p;
            if (second< -p/2) second+=p;
            if (!d && !second) return true;
            for (int j=0; j<5; ++j) {
                if (d==a[j] && second==b[j]) return true;
                if (d==-a[j] && second==-b[j]) return true;
            }
        }
    }
    return false;
}

#ifndef PELL_JOIN_LIBRARY
struct Pairs {
    Search search{nullptr};
    const std::vector<Pattern> compact=adaptive(search.table);
    Results found;
    std::set<Vector> survivors;
    I singles=0, general=0;

    void last(Vector v, int mask, int block, int mass, int budget) {
        if (!(block&(block-1))) {
            const int missing=__builtin_ctz(unsigned(block));
            assert(mass==1);
            v[missing]=0;
            singles+=budget;
            for (const auto& field : search.destinations[missing]) {
                if (mask&(1<<field.index)) continue;
                search.test(v,budget,field,found);
                if (found.all) break;
            }
            if (found.all) {
                for (int x=1; x<=budget; ++x) {
                    v[missing]=x;
                    survivors.insert(v);
                }
            } else {
                for (int x : found.touched) {
                    v[missing]=x;
                    survivors.insert(v);
                }
            }
            found.clear();
            return;
        }
        const Vector base=v;
        for (int x=1; x*mass<=budget; ++x) {
            ++general;
            for (int i=0; i<6; ++i)
                if (block&(1<<i)) v[i]=x*base[i];
            for (const auto& field : search.destinations[0]) {
                if (mask&(1<<field.index)) continue;
                if (!four(field,compact,v)) continue;
                survivors.insert(v);
                break;
            }
        }
    }

    // Each block is an independent positive multiple of a primitive ray.
    // Leave the lightest block until last to batch all singleton sweeps.
    void enumerate(Vector v, const Vector& labels, int mask) {
        std::vector<std::pair<int,int>> blocks;
        for (int left=63; left;) {
            int block=labels[__builtin_ctz(unsigned(left))];
            assert(block && (left&block)==block);
            int weight=0;
            for (int i=0; i<6; ++i) {
                if (!(block&(1<<i))) continue;
                assert(labels[i]==block);
                weight+=v[i];
            }
            blocks.emplace_back(weight,block);
            left^=block;
        }
        assert(blocks.size()==2 || blocks.size()==3);
        std::sort(blocks.begin(),blocks.end(),std::greater<>());
        auto [first,one]=blocks.front();
        auto [last_mass,final_block]=blocks.back();
        const int second=blocks.size()==3 ? blocks[1].first : 0;
        Vector copy=v;
        for (int x=1; first*x+second+last_mass<=limit; ++x) {
            for (int i=0; i<6; ++i)
                if (one&(1<<i)) copy[i]=x*v[i];
            if (!second) {
                last(copy,mask,final_block,last_mass,limit-first*x);
                continue;
            }
            for (int y=1; first*x+second*y+last_mass<=limit; ++y) {
                for (int i=0; i<6; ++i)
                    if (blocks[1].second&(1<<i)) copy[i]=y*v[i];
                last(copy,mask,final_block,last_mass,limit-first*x-second*y);
            }
        }
    }
};

void check_pairs() {
    Pairs panel;
    Vector v{},labels{};
    int mask=0, count=0;
    while (std::cin>>v[0]) {
        for (int i=1; i<6; ++i) std::cin>>v[i];
        for (int& b : labels) std::cin>>b;
        std::cin>>mask;
        assert(std::cin && mask>0 && mask<32 && __builtin_popcount(unsigned(mask))==2);
        assert(*std::min_element(v.begin(),v.end())>0);
        panel.enumerate(v,labels,mask);
        ++count;
    }
    assert(std::cin.eof() && count==124178);
    assert(panel.singles==45987066 && panel.general==3759520);
    assert(panel.survivors.size()==336);
    for (const auto& row : panel.survivors) {
        for (int i=0; i<6; ++i) std::cout << (i?" ":"") << row[i];
        std::cout << '\n';
    }
}
#endif
} // namespace

#ifndef PELL_JOIN_LIBRARY
int main(int argc, char** argv) {
    if (argc==2 && std::string_view(argv[1])=="--pairs") {
        check_pairs();
        return 0;
    }
    const bool control=argc==3 && std::string_view(argv[1])=="--control";
    const bool tuples=control || (argc==2 && std::string_view(argv[1])=="--tuples");
    if (argc!=1 && !tuples) return 2;
    std::map<Vector,int> joined;
    Search search(control ? argv[2] : nullptr);
    Results found;
    Vector v{};
    int seeds=0, families=0, source=0;
    std::array<I,6> counts{};
    while (std::cin>>v[0]) {
        for (int i=1; i<6; ++i) std::cin>>v[i];
        std::cin>>source;
        assert(std::cin && source>0 && source<32 && __builtin_popcount(unsigned(source))==1);
        int missing=std::find(v.begin(),v.end(),0)-v.begin();
        assert(missing<6 && std::count(v.begin(),v.end(),0)==1);
        const int budget=limit-std::accumulate(v.begin(),v.end(),0);
        assert(*std::min_element(v.begin(),v.end())==0 && budget>0);
        ++seeds;
        for (const auto& field : search.destinations[missing]) {
            if ((source|found.all)&(1<<field.index)) continue;
            if (control) search.verify(v,budget,field,found);
            else search.test(v,budget,field,found);
        }
        if (found.all) ++families;
        auto add=[&](int x) {
            const int mask=found.all | found.at[x];
            assert(__builtin_popcount(unsigned(mask))==1 && !(mask&source));
            v[missing]=x;
            int& destinations=joined[v];
            assert(!destinations || destinations==(source|mask));
            destinations=source|mask;
        };
        if (found.all) {
            for (int x=1; x<=budget; ++x) add(x);
        } else {
            for (int x : found.touched) add(x);
        }
        counts[__builtin_popcount(unsigned(found.all))]+=budget-int(found.touched.size());
        for (int x : found.touched) {
            const int mask=found.all | found.at[x];
            ++counts[__builtin_popcount(unsigned(mask))];
        }
        found.clear();
    }
    assert(std::cin.eof() && seeds==174462 && families==5);
    assert((counts==std::array<I,6>{141256238,11857,0,0,0,0}));
    assert(joined.size()==11856);
    std::array<int,32> pattern{};
    for (const auto& [row,mask] : joined) {
        ++pattern[mask];
        if (tuples) {
            for (int x : row) std::cout << x << ' ';
            std::cout << mask << '\n';
        }
    }
    if (tuples) return 0;
    std::cout << "Distinct " << joined.size() << '\n';
    for (int i=0; i<32; ++i) if (pattern[i]) std::cout << i << ' ' << pattern[i] << '\n';
    std::cout << "Seeds " << seeds << " families " << families << '\n';
    for (I n : counts) std::cout << n << ' ';
    std::cout << '\n';
}
#endif
