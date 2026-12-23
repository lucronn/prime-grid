// Signed target for B = (p_i p_j p_k p_l) 2^53. Group the outer two
// indices together to keep the two sets of pair products balanced.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using U = uint32_t;
using W = uint64_t;
using Wide = unsigned __int128;
constexpr U axes = 160;
constexpr U stride = 1u<<23;
constexpr U buckets = 4096;
constexpr U low = 77137917;
constexpr U high = 90999999;

void check(bool ok) {
    if (!ok) throw std::logic_error("invalid normalized quartet");
}

// Montgomery product with R=2^64. With q=1 mod 2^23 the inverse
// is a quadratic polynomial. All arguments are in [0,q), q<2^44.
struct Mod {
    W q, inv, one;
    explicit Mod(W p) : q(p),inv(1-(p-1)+(p-1)*(p-1)),one((Wide(1)<<64)%p) {
        check(q*inv==1);
    }
    W mul(W x,W y) const {
        Wide z = Wide(x)*y;
        W m = W(z)*inv;
        W d = W(z>>64)-W((Wide(m)*q)>>64);
        return d>=q ? d+q : d;
    }
    W power(W x,W exponent) const {
        W result = one;
        while (exponent) {
            if (exponent&1) result=mul(result,x);
            x=mul(x,x);
            exponent>>=1;
        }
        return result;
    }
};

struct Pair {
    U a,b,d;
};

U hash_key(W x) {
    return (x*0x9e3779b97f4a7c15ULL)>>52;
}

int main() {
    std::array<W,axes> p;
    for (auto& value:p) check(bool(std::cin>>value) && value>=5 && value<=953);
    std::vector<U> odd;
    bool used[axes][axes]={}, inner[axes][axes]={};
    U n;
    check(bool(std::cin>>n) && n==105634);
    for (U r=0;r<n;++r) {
        U i,j,k,l;
        check(bool(std::cin>>i>>j>>k>>l) && i<j && j<k && k<l && l<axes);
        W d=p[i]*p[j]*p[k]*p[l];
        check(d>=low && d<=high && (odd.empty() || odd.back()<d));
        odd.push_back(d);
        used[i][l]=true;
        inner[j][k]=true;
    }
    std::vector<Pair> left,right;
    for (U a=0;a<axes;++a) for (U b=a+1;b<axes;++b) {
        Pair pair{a,b,U(p[a]*p[b])};
        if (used[a][b]) left.push_back(pair);
        if (inner[a][b]) right.push_back(pair);
    }
    check(left.size()==1766 && right.size()==2487);
    std::vector<U> factors(n);
    std::array<int,buckets> head;
    std::vector<int> next(left.size());
    std::vector<W> keys(left.size());
    std::array<W,axes> forward,reverse,prefix;
    std::vector<W> primes;
    W q;
    while (std::cin>>q) {
        check(q%stride==1 && q<(1ULL<<44) && (primes.empty() || primes.back()<q));
        primes.push_back(q);
    }
    check(std::cin.eof() && !primes.empty());
    size_t matches=0, exclusions=0;
    auto start=std::chrono::steady_clock::now();
    for (W prime:primes) {
        Mod m(prime);
        W product=m.one;
        for (U i=0;i<axes;++i) {
            W x=(Wide(p[i])<<64)%prime;
            for (int bit=0;bit<22;++bit) x=m.mul(x,x);
            forward[i]=x;
            prefix[i]=product;
            product=m.mul(product,x);
        }
        // Invert all axes together, folding 2^(-53L) into one
        // factor of every right pair after the batch inversion.
        W inverse=m.power(product,prime-2);
        for (int i=axes-1;i>=0;--i) {
            reverse[i]=m.mul(prefix[i],inverse);
            inverse=m.mul(inverse,forward[i]);
        }
        check(inverse==m.one);
        W scale=m.power(m.one*2%prime,prime-1-(W(53)*(stride/2))%(prime-1));
        for (U i=0;i<axes;++i) prefix[i]=m.mul(reverse[i],scale);

        head.fill(-1);
        for (U pos=0;pos<left.size();++pos) {
            Pair outer=left[pos];
            W key=m.mul(forward[outer.a],forward[outer.b]);
            U slot=hash_key(key);
            next[pos]=head[slot];
            head[slot]=int(pos);
            keys[pos]=key;
        }
        for (Pair mid:right) {
            W key=prime-m.mul(prefix[mid.a],reverse[mid.b]);
            for (int pos=head[hash_key(key)];pos>=0;pos=next[pos]) {
                if (keys[pos]!=key) continue;
                Pair outer=left[pos];
                if (outer.a>=mid.a || mid.b>=outer.b) continue;
                W d=W(outer.d)*mid.d;
                if (d<low || d>high) continue;
                auto it=std::lower_bound(odd.begin(),odd.end(),d);
                check(it!=odd.end() && *it==d);
                ++matches;
                U& t=factors[it-odd.begin()];
                if (!t) {
                    t=U((prime-1)/stride);
                    ++exclusions;
                }
            }
        }
    }
    double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::cerr<<primes.size()<<' '<<matches<<' '<<exclusions<<' '<<seconds<<'\n';
    std::cout.write(reinterpret_cast<const char*>(factors.data()),n*sizeof(U));
    check(bool(std::cout));
}
