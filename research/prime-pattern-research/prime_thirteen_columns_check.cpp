// Independent tests on the 13-prime line. Build as C++17 with assertions.
// Coordinates are prime = 15113803 + 210*y, using the proved |y| <= 1011.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <string>
#include <vector>

#ifdef NDEBUG
#error Enable the proof and coverage checks.
#endif

namespace {
using Int = std::int64_t;
using Moments = std::array<Int,4>;
using Counts = std::array<int,13>;
using Values = std::vector<int>;
constexpr int center = 15113803, step = 143, limit = 1011;
const Values original{-858,-715,-572,-429,-286,-143,0,143,286,429,572,715,858};
const Values planted{-858,-715,-572,-429,-286,-143,22,88,363,429,495,770,836};

bool prime(int n) {
    for (int d=2; d*d<=n; ++d)
        if (n%d == 0) return false;
    return n>1;
}

int mod(Int x, int p) {
    const int r = int(x%p);
    return r<0 ? r+p : r;
}

Moments add(Moments m, Int x) {
    Int v=x;
    for (auto& s : m) {
        s += v;
        v *= x;
    }
    return m;
}

Moments totals(const Values& values, int shift=0) {
    Moments m{};
    for (int y : values) m = add(m,y-shift);
    return m;
}

// Directly count every small residue multiset, including classes repeated
// p times. Test stationary polynomials when one nonzero class occurs.
std::vector<Counts> patterns(int p) {
    const auto goal = totals(original);
    std::vector<Counts> result;
    Counts histogram{};
    auto walk = [&](auto& self, int r, int left, Moments m) -> void {
        if (r == p) {
            if (left) return;
            for (int j=0; j<4; ++j)
                if ((m[j]-goal[j])%p) return;
            Values nonzero;
            for (int j=1; j<p; ++j)
                if (histogram[j]) nonzero.push_back(j);
            if (nonzero.empty() && goal[3]%(p*p)) return;
            if (nonzero.size() == 1) {
                const int a = nonzero[0];
                // Derivatives of both polynomials vanish at 0 and a.
                if ((3*a*(m[1]-goal[1])-2*(m[2]-goal[2]))%(p*p)) return;
                if ((4*a*(m[2]-goal[2])-3*(m[3]-goal[3]))%(p*p)) return;
            }
            assert(nonzero.empty() || nonzero.size() >= 4);
            result.push_back(histogram);
            return;
        }
        const int top = (center+210*r)%p ? left : 0;
        for (int n=0; n<=top; ++n) {
            histogram[r] = n;
            self(self,r+1,left-n,m);
            m = add(m,r);
        }
    };
    walk(walk,0,13,{});
    return result;
}

Int choose(int n, int k) {
    Int c=1;
    for (int j=1; j<=k; ++j) c=c*(n+1-j)/j;
    return c;
}

// Count joint histograms before prime-cell capacity checks. Once row zero
// has been handled, columns with equal remaining heights are interchangeable.
Int layouts(Counts rows, const Counts& columns, int kept) {
    if (rows[0]<kept || columns[0]<kept) return 0;
    rows[0]-=kept;
    const int held=columns[0]-kept;
    const int ones=int(std::count(columns.begin()+1,columns.end(),1));
    const int twos=int(std::count(columns.begin()+1,columns.end(),2));
    Int memo[11][14][7]{};
    auto count = [&](auto& self, int i, int s, int d) -> Int {
        if (i==11) return s==0 && d==0;
        auto& cached=memo[i][s][d];
        if (cached) return cached-1;
        Int n=0;
        for (int z=0; z<=d && 2*z<=rows[i]; ++z) {
            for (int y=0; y<=d-z && y+2*z<=rows[i]; ++y) {
                int x=rows[i]-y-2*z;
                if (x>s) continue;
                int single=s-x+y+(i==0 && held==1);
                int doubled=d-y-z+(i==0 && held==2);
                n+=choose(s,x)*choose(d,y)*choose(d-y,z)*self(self,i+1,single,doubled);
            }
        }
        cached=n+1;
        return n;
    };
    return count(count,0,ones,twos);
}

void residues(const std::vector<Counts>& seven, const std::vector<Counts>& eleven,
              const std::vector<Counts>& thirteen) {
    assert(seven.size()==8);
    for (const auto& h : seven) {
        Counts balanced{1,2,2,2,2,2,2};
        if (h==balanced) continue;
        Counts extra{0,1,1,1,1,1,1};
        for (int i=0; i<7; ++i)
            if (h[i]>=7) extra[i]+=7;
        assert(h==extra);
    }
    std::set<int> possible, remainder;
    const Int c = center%11;
    const int target = mod(13*c*c*c*c*c,11);
    for (const auto& h : eleven) {
        Int value = 0;
        for (int j=0; j<11; ++j) {
            const Int a = (center+210*j)%11;
            value += h[j]*a*a*a*a*a;
        }
        const int fifth = mod(value,11);
        assert((fifth==target)==(h[0]==13));
        possible.insert(fifth);
        if (*std::max_element(h.begin(),h.end())<=4) remainder.insert(fifth);
    }
    std::cout << "Fifth target " << target << ", possible before the column test";
    for (int value : possible) std::cout << " " << value;
    std::cout << "\n";
    assert(remainder==std::set<int>({1,3,5,10}));

    // Translate every surviving histogram to ordinary prime coordinates.
    // Its singleton t is nonzero, and the six doubled classes are
    // t*(1+n) for the six quadratic nonresidues n modulo thirteen.
    std::set<int> singletons;
    std::set<int> squares;
    for (int a=0; a<13; ++a) squares.insert(a*a%13);
    for (const auto& h : thirteen) {
        if (*std::max_element(h.begin(),h.end())>=5) continue;
        Counts prime_classes{};
        for (int i=0; i<13; ++i) prime_classes[(center+210*i)%13]=h[i];
        assert(std::count(h.begin(),h.end(),1)==1);
        int t=int(std::find(prime_classes.begin(),prime_classes.end(),1)-prime_classes.begin());
        assert(t && singletons.insert(t).second);
        int product=1;
        Int fifth=0, sixth=0, seventh=0;
        for (int n=0; n<13; ++n) {
            const Int x=t*(1+n)%13;
            const int copies=prime_classes[x];
            assert(copies == (n==0 ? 1 : squares.count(n) ? 0 : 2));
            for (int i=0; i<copies; ++i) {
                product=product*int(x)%13;
                fifth+=x*x*x*x*x;
                sixth+=x*x*x*x*x*x;
                seventh+=x*x*x*x*x*x*x;
            }
        }
        assert(product==4*t%13 && fifth%13==0 && sixth%13==t*t*t*t*t*t%13);
        assert(seventh%13==7*t*sixth%13);
        Values labels;
        for (int y=0; y<13; ++y) labels.insert(labels.end(),h[y],y);
        assert(labels.size()==13);
        Counts ordered{};
        std::array<int,7> distances{};
        for (int i=0; i<13; ++i) {
            for (int j=0; j<13; ++j) {
                if (i==j) continue;
                const int delta=mod(labels[j]-labels[i],13);
                ++ordered[delta];
                if (i<j) ++distances[std::min(delta,13-delta)];
            }
        }
        assert(std::all_of(ordered.begin(),ordered.end(),[](int n){ return n==12; }));
        assert(distances[0]==6);
        assert(std::all_of(distances.begin()+1,distances.end(),[](int n){ return n==12; }));
    }
    assert(singletons.size()==12);
    std::cout << "Singleton products, sums and 78 pair distances checked for all twelve classes\n";
    for (int kept : {0,1}) {
        Int count=0, pairs=0;
        for (const auto& a : eleven) {
            if (*std::max_element(a.begin(),a.end())>4) continue;
            for (const auto& b : thirteen) {
                if (*std::max_element(b.begin(),b.end())>2) continue;
                Int n=layouts(a,b,kept);
                count+=n;
                pairs+=n>0;
            }
        }
        std::cout << "Kept, pairs, joint layouts " << kept << " " << pairs << " " << count << "\n";
    }
}

// All four-subsets of one column. The exact first two moments leave a
// small list. Reconstruct each possible completion in the original y units.
struct Quads {
    static constexpr int bins = 1<<19;
    struct Entry { int key, next; std::array<unsigned char,4> index; };
    const Values& column;
    int p, shift;
    std::vector<int> head = std::vector<int>(bins,-1);
    std::vector<Entry> entries;

    static int bucket(unsigned key) {
        return (key*2654435761u)>>13;
    }

    Quads(const Values& c, int modulus, int origin) : column(c), p(modulus), shift(origin) {
        assert(c.size()<=255);
        entries.reserve(c.size()*(c.size()-1)*(c.size()-2)*(c.size()-3)/24);
        std::array<unsigned char,4> indices{};
        auto insert = [&](auto& self, int depth, int start, int key) -> void {
            if (depth==4) {
                int& first = head[bucket(key)];
                entries.push_back({key,first,indices});
                first = int(entries.size())-1;
                return;
            }
            for (int i=start; i+4-depth<=int(c.size()); ++i) {
                assert((c[i]-shift)%p==0);
                const int w = (c[i]-shift)/p;
                assert(w>=-93 && w<=93);
                indices[depth] = static_cast<unsigned char>(i);
                self(self,depth+1,i+1,key+w+1024*w*w);
            }
        };
        insert(insert,0,0,512);
    }

    template<class Emit>
    void lookup(Int sum, Int squares, int start, Emit emit) const {
        if (4*squares < sum*sum || squares>4*93*93) return;
        const int key = int(512+sum+1024*squares);
        for (int i=head[bucket(key)]; i!=-1; i=entries[i].next) {
            const auto& e = entries[i];
            if (e.key==key && e.index[0]>=start) emit(e.index);
        }
    }
};

struct Search {
    int p;
    std::array<Values,13> cells;
    std::set<Values> answers;
    std::int64_t examined=0, lifted=0, feasible=0;

    explicit Search(int modulus, bool control) : p(modulus) {
        int count=0;
        for (int y=-limit; y<=limit; ++y) {
            if (!prime(center+210*y) && !(control && (y==22 || y==770))) continue;
            cells[mod(y,p)].push_back(y);
            ++count;
        }
        assert(count==(control ? 545 : 543));
    }

    void accept(Values values) {
        assert(values.size()==13);
        if (totals(values)!=totals(original)) return;
        std::sort(values.begin(),values.end());
        if (std::adjacent_find(values.begin(),values.end())==values.end())
            answers.insert(values);
    }

    // In the single-column case, choose nine positions according to the
    // other prime's histogram. Leave four unconstrained and look them up
    // by two exact moments. Duplicates across partitions are harmless.
    void single(const std::vector<Counts>& patterns_other) {
        const int q = step/p;
        Quads four(cells[0],p,0);
        std::array<Values,13> groups;
        for (int y : cells[0]) groups[mod(y,q)].push_back(y);
        const auto goal = totals(original);
        Int partials = 0;
        for (auto h : patterns_other) {
            bool fits = true;
            for (int r=0; r<q; ++r)
                if (h[r] > int(groups[r].size())) fits = false;
            if (!fits) continue;
            for (int j=0; j<4; ++j) {
                int best=-1;
                for (int r=0; r<q; ++r) {
                    if (!h[r]) continue;
                    if (best<0 || (groups[r].size()+1)*h[best] > (groups[best].size()+1)*h[r])
                        best = r;
                }
                --h[best];
            }
            Values rows, chosen;
            for (int r=0; r<q; ++r) rows.insert(rows.end(),h[r],r);
            assert(rows.size()==9);
            auto visit = [&](auto& self, int start, Int sum, Int squares) -> void {
                const size_t k = chosen.size();
                if (k==rows.size()) {
                    ++partials;
                    four.lookup(-sum,goal[1]/(p*p)-squares,0,[&](auto indices) {
                        Values values = chosen;
                        for (auto i : indices) values.push_back(cells[0][i]);
                        accept(values);
                    });
                    return;
                }
                const auto& options = groups[rows[k]];
                for (int i=start; i<int(options.size()); ++i) {
                    const int w=options[i]/p;
                    chosen.push_back(options[i]);
                    const bool same = k+1<rows.size() && rows[k+1]==rows[k];
                    self(self,same ? i+1 : 0,sum+w,squares+w*w);
                    chosen.pop_back();
                }
            };
            visit(visit,0,0,0);
        }
        std::cout << "All in one column " << p << " nine-point selections " << partials
                  << " answers " << answers.size() << "\n";
    }
};

// A pivot in a nonzero residue r is z = r + p*d. The second,
// third and fourth equations determine the three singleton d mod p
// through coefficients j*r^(j-1). Use the two remaining quotients
// to distinguish allowed lifts. All calculations here use z = y-shift.
template<int P>
struct Eliminate {
    static constexpr int square=P*P, cube=square*P;
    struct Pick { std::array<int,3> y{}; Moments powers{}; };
    struct Digits { int a,b,c; };
    struct Item { Pick choice; Digits low; };
    struct Pivot { Pick choice; int previous; };
    std::array<int,cube> inverse{};
    std::vector<int> heads = std::vector<int>(cube*cube,-1);
    std::vector<Pivot> triples;
    std::vector<std::uint64_t> occupied = std::vector<std::uint64_t>((cube*cube+63)/64);
    const Quads four;
    Search& check;
    int count, shift;
    std::array<int,3> residues{};
    Moments target, base{};

    Eliminate(Search& s, int size, int origin)
        : four(s.cells[origin],P,origin), check(s), count(size), shift(origin),
          target(totals(original,origin)) {
        assert(s.p==P);
    }

    void linear_system() {
        inverse.fill(-1);
        for (int code=0; code<cube; ++code) {
            int a=0,b=0,c=0;
            for (int i=0, digits=code; i<3; ++i, digits/=P) {
                const int v=residues[i], d=digits%P;
                a+=2*v*d;
                b+=3*v*v*d;
                c+=4*v*v*v*d;
            }
            int key=a%P + P*(b%P + P*(c%P));
            assert(inverse[key]==-1);
            inverse[key]=code;
        }
    }

    static Digits reduced(const Moments& m) {
        return {mod(m[1],P),mod(m[2],square),mod(m[3],cube)};
    }

    static Moments quotient(Moments a, const Moments& b) {
        for (int j=0; j<4; ++j) {
            assert((a[j]-b[j])%P==0);
            a[j]=(a[j]-b[j])/P;
        }
        return a;
    }

    int bucket(Digits z) const {
        const int first=inverse[z.a+P*(z.b%P+P*(z.c%P))];
        return first*cube+z.b/P+P*(z.c/P);
    }

    void pivots(const Values& positions) {
        for (int i=0; i<3; ++i) {
            residues[i]=mod(positions[i]-shift,P);
            base=add(base,residues[i]);
        }
        linear_system();
        for (int a : check.cells[positions[0]])
            for (int b : check.cells[positions[1]])
                for (int c : check.cells[positions[2]]) {
                    Pick t{{a,b,c},add(add(add({},a-shift),b-shift),c-shift)};
                    const int key=bucket(reduced(quotient(t.powers,base)));
                    int code=0;
                    for (int i=2; i>=0; --i)
                        code=P*code+mod((t.y[i]-shift-residues[i])/P,P);
                    assert(key/cube==code);
                    occupied[key>>6] |= std::uint64_t(1)<<(key&63);
                    triples.push_back({t,heads[key]});
                    heads[key]=int(triples.size())-1;
                }
    }

    std::vector<Item> free_group(const Values& slots, bool complement) {
        assert(!slots.empty() && slots.size()<=3);
        Moments anchor{};
        for (int r : slots) anchor=add(anchor,mod(r-shift,P));
        for (int i=0; i<4; ++i) base[i]+=anchor[i];
        std::vector<Item> out;
        Pick curr;
        auto build = [&](auto& self, size_t pos, size_t start, Moments totals) -> void {
            if (pos==slots.size()) {
                curr.powers=totals;
                Moments digits=quotient(totals,anchor);
                if (complement) {
                    const auto offset=quotient(target,base);
                    for (int i=0; i<4; ++i) digits[i]=offset[i]-digits[i];
                }
                out.push_back({curr,reduced(digits)});
                return;
            }
            const auto& options=check.cells[slots[pos]];
            for (size_t i=start; i<options.size(); ++i) {
                curr.y[pos]=options[i];
                const bool same=pos+1<slots.size() && slots[pos]==slots[pos+1];
                self(self,pos+1,same ? i+1 : 0,add(totals,options[i]-shift));
            }
        };
        build(build,0,0,{});
        return out;
    }

    // Remaining column values w=(y-shift)/p have exact prescribed sums.
    // Their Gram matrix for 1,w,w² must be positive semidefinite.
    bool residual(const Pick& a, const Pick& b, const Pick& c, Moments& rest) const {
        int power=1;
        for (int j=0; j<4; ++j) {
            power*=P;
            const Int missing = target[j]-a.powers[j]-b.powers[j]-c.powers[j];
            assert(missing%power==0);
            rest[j]=missing/power;
        }
        const auto [u,v,w,z]=rest;
        if (v<0 || z<0 || count*v<u*u || v*z<w*w) return false;
        return (count*v-u*u)*z-count*w*w+2*u*v*w-v*v*v>=0;
    }

    void fill(const Pick& a, const Pick& b, const Pick& c, size_t n, const Moments& rest) {
        const auto& ys=four.column;
        std::array<int,4> earlier{};
        auto visit = [&](auto& self, int depth, int first, Moments m) -> void {
            const int left = count-depth;
            if (left*m[1]<m[0]*m[0] || m[3]<0) return;
            if (left==4) {
                four.lookup(m[0],m[1],first,[&](auto indices) {
                    Moments sum{};
                    for (auto index : indices) sum=add(sum,(ys[index]-shift)/P);
                    if (sum!=m) return;
                    Values values(a.y.begin(),a.y.end());
                    values.insert(values.end(),b.y.begin(),b.y.begin()+n);
                    values.insert(values.end(),c.y.begin(),c.y.begin()+10-count-n);
                    values.insert(values.end(),earlier.begin(),earlier.begin()+depth);
                    for (auto index : indices) values.push_back(ys[index]);
                    check.accept(values);
                });
                return;
            }
            for (int i=first; i+left<=int(ys.size()); ++i) {
                const Int w=(ys[i]-shift)/P;
                if (left*w+left*(left-1)/2>m[0]) break;
                earlier[depth]=ys[i];
                self(self,depth+1,i+1,{m[0]-w,m[1]-w*w,m[2]-w*w*w,m[3]-w*w*w*w});
            }
        };
        visit(visit,0,0,rest);
    }

    void solve(const Counts& h) {
        Values singles, repeated;
        for (int r=0; r<P; ++r) {
            if (r==shift) continue;
            if (h[r]==1) singles.push_back(r);
            if (h[r]>1) repeated.insert(repeated.end(),h[r],r);
        }
        assert(singles.size()>=3 && singles.size()+repeated.size()==size_t(13-count));
        std::sort(singles.begin(),singles.end(),[&](int a,int b){
            return check.cells[a].size()>check.cells[b].size();
        });
        pivots(singles);
        repeated.insert(repeated.end(),singles.begin()+3,singles.end());
        size_t cut=repeated.size()/2;
        while (cut<repeated.size() && repeated[cut]==repeated[cut-1]) ++cut;
        assert(cut<repeated.size() && repeated[cut-1]!=repeated[cut]);
        const auto lhs=free_group(Values(repeated.begin(),repeated.begin()+cut),false);
        const auto rhs=free_group(Values(repeated.begin()+cut,repeated.end()),true);
        check.examined+=Int(lhs.size())*rhs.size();
        for (const auto& x : lhs) {
            for (const auto& y : rhs) {
                Digits left{y.low.a-x.low.a,y.low.b-x.low.b,y.low.c-x.low.c};
                if (left.a<0) left.a+=P;
                if (left.b<0) left.b+=square;
                if (left.c<0) left.c+=cube;
                const int key=bucket(left);
                if (!(occupied[key>>6]>>(key&63)&1)) continue;
                for (int j=heads[key]; j>=0; j=triples[j].previous) {
                    ++check.lifted;
                    const Pick& t=triples[j].choice;
                    Moments rest;
                    if (residual(t,x.choice,y.choice,rest)) {
                        ++check.feasible;
                        fill(t,x.choice,y.choice,cut,rest);
                    }
                }
            }
        }
    }
};

template<int P>
void check_group(const std::vector<Counts>& histograms, int count, bool any_column,
                 bool control=false) {
    Search test(P,control);
    Counts cases{};
    std::array<Int,P> lifted{}, feasible{};
    for (const auto& h : histograms) {
        for (int column=0; column<(any_column ? P : 1); ++column) {
            if (h[column]!=count) continue;
            ++cases[column];
            const auto before=test.lifted, passed=test.feasible;
            Eliminate<P> search(test,count,column);
            search.solve(h);
            lifted[column]+=test.lifted-before;
            feasible[column]+=test.feasible-passed;
        }
    }
    for (int column=0; column<P; ++column) {
        if (!cases[column]) continue;
        std::cout << "p, size, column, cases, lifted, Gram " << P << " " << count << " "
                  << column << " " << cases[column] << " " << lifted[column] << " "
                  << feasible[column] << "\n";
    }
    std::cout << "p, size, control, free, lifted, Gram, solutions " << P << " "
              << count << " " << control << " " << test.examined << " "
              << test.lifted << " " << test.feasible << " " << test.answers.size() << std::endl;
    for (const auto& answer : test.answers) {
        for (int y : answer) std::cout << y << ' ';
        std::cout << "\n";
    }
    if (control) assert(test.answers.count(planted));
    else assert(test.answers.empty());
}
} // namespace

int main(int argc, char** argv) {
    const std::string stage=argc==2 ? argv[1] : "all";
    assert(argc<=2 && (stage=="all" || stage=="basic" || stage=="six" ||
                       stage=="five" || stage=="structure"));
    const auto eleven=patterns(11), thirteen=patterns(13);
    assert(eleven.size()==38 && thirteen.size()==109);
    residues(patterns(7),eleven,thirteen);
    // The only multiplicities at least 5 in the first grid are 6, 8,
    // and 13. The second grid has only 5, 7 and 13 above four.
    for (const auto& h : eleven)
        for (int n : h) assert(n<5 || n==6 || n==8 || n==13);
    for (const auto& h : thirteen)
        for (int n : h) assert(n<4 || n==5 || n==7 || n==13);

    if (stage=="basic" || stage=="all") {
        assert(totals(original)==totals(planted));
        Search changed(11,true);
        changed.single(thirteen);
        assert(changed.answers.count(planted) && changed.answers.count(original));
        check_group<13>(thirteen,7,false,true);
        Search first(11,false), second(13,false);
        first.single(thirteen);
        second.single(eleven);
        assert(first.answers==std::set<Values>{original} && first.answers==second.answers);
        check_group<11>(eleven,8,true);
        check_group<13>(thirteen,7,true);
    }
    if (stage=="six" || stage=="all") check_group<11>(eleven,6,true);
    if (stage=="five" || stage=="all") check_group<13>(thirteen,5,true);
}
