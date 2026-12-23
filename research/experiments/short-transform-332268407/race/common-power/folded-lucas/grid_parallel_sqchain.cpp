// Compare direct progressions and small rational representatives on one thread.
#include "grid_strip_lift.cpp"  // small_power, power and square_root
#include <algorithm>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <numeric>
#include <utility>

#ifdef NDEBUG
#error Keep assertion checks enabled.
#endif

constexpr U cutoff = 4'000'000, total = 1'694'577'218'886;
constexpr U exponent = 109'051'904;
constexpr I edge = 1'301'758;
using Hits = std::vector<std::pair<I,U>>;

struct Root {
    U p, r;
};

std::vector<Root> prepare_roots(U minimum, U limit) {
    std::vector<bool> divided(limit+1);
    std::vector<Root> roots;
    for (U p=2; p<=limit; ++p) {
        if (divided[p]) continue;
        for (U j=p*p; j<=limit; j+=p) divided[j]=true;
        if (p<=minimum || p<5) continue;
        U residue = p%24;
        if (residue!=1 && residue!=5 && residue!=19 && residue!=23) continue;
        U r = square_root(6%p,p)*small_power(3,12,p)%p;
        assert((r*r)%p == total%p);
        roots.push_back({p,r});
    }
    return roots;
}

void check_hits(U p, U r, const std::vector<char>& old, Hits& hits) {
    U third = (p%3==1 ? 2*p+1 : p+1)/3;
    U inverse_y = p < (U{1}<<32) ? small_power(third,exponent,p) :
                                    power(third,exponent,p);
    for (U root : {r,p-r}) {
        I j = I(root)-I(inverse_y);
        if (j>edge) j -= I(p);
        if (j< -edge) j += I(p);
        if (-edge<=j && j<=edge && j%2==0 && old[(j+edge)/2])
            hits.emplace_back(j,p);
    }
}

Hits direct(const std::vector<char>& old, U limit) {
    Hits hits;
    for (auto [p,r] : prepare_roots(cutoff,limit)) check_hits(p,r,old,hits);
    return hits;
}

Hits rational(const std::vector<char>& old) {
    Hits hits;
    auto roots = prepare_roots(3,cutoff);
    std::vector<U> rest(cutoff+1);
    U large_count = 0, log_low = 0, log_high = 0;
    for (U d=1; d<=3; ++d) {
        const U square = d*d*total;
        for (U h=1; h<=cutoff; ++h) {
            U value = square > h*h ? square-h*h : h*h-square;
            assert(value && value < cutoff*cutoff);
            if (std::gcd(h,d)!=1) value=1;
            value >>= __builtin_ctzll(value);
            while (value%3==0) value/=3;
            rest[h]=value;
        }
        for (auto [p,r] : roots) {
            U root = d*r%p;
            for (U start : {root,p-root})
                for (U h=start; h<=cutoff; h+=p) {
                    U value = rest[h];
                    if (value==1) continue;
                    assert(value%p==0);
                    do value /= p; while (value%p==0);
                    rest[h] = value;
                }
        }
        for (U h=1; h<=cutoff; ++h) {
            U p = rest[h];
            if (p==1) continue;
            assert(p>cutoff);
            if (p>20*cutoff) {
                ++large_count;
                log_low += (U{1}<<63)/p;
                log_high += (U{1}<<63)/(p-2)+1;
            }
            U numerator = h;
            while (numerator%d) numerator += p;
            check_hits(p,numerator/d,old,hits);
        }
    }
    std::printf("Beyond80M %llu %llu %llu\n",
                (unsigned long long)large_count,(unsigned long long)log_low,
                (unsigned long long)log_high);
    return hits;
}

int main(int argc, char** argv) {
    assert(argc==3);
    std::vector<char> old(edge+1);
    std::ifstream input(argv[1],std::ios::binary);
    input.read(old.data(),old.size());
    assert(input && std::count(old.begin(),old.end(),1)==149053);
    std::clock_t start = std::clock();
    auto base=direct(old,4*cutoff);
    double seconds = double(std::clock()-start)/CLOCKS_PER_SEC;
    start = std::clock();
    auto extended=rational(old);
    double extra = double(std::clock()-start)/CLOCKS_PER_SEC;
    start = std::clock();
    auto wider=direct(old,20*cutoff);
    double full = double(std::clock()-start)/CLOCKS_PER_SEC;
    std::sort(base.begin(),base.end());
    std::sort(extended.begin(),extended.end());
    std::sort(wider.begin(),wider.end());
    extended.erase(std::unique(extended.begin(),extended.end()),extended.end());
    Hits overlap;
    std::ofstream output(argv[2]);
    for (auto [j,p] : extended) {
        if (p<=4*cutoff) overlap.emplace_back(j,p);
        if (p<=20*cutoff) assert(std::binary_search(wider.begin(),wider.end(),std::make_pair(j,p)));
        output << j << ' ' << p << " 1\n";
    }
    for (auto [j,p] : wider)
        if (!std::binary_search(extended.begin(),extended.end(),std::make_pair(j,p)))
            output << j << ' ' << p << " 0\n";
    output.close();
    assert(output && base==overlap);
    std::printf("Native direct and rational CPU s %.5f %.5f, distinct incidences %zu %zu\n",
                seconds,extra,base.size(),extended.size());
    std::printf("Native wider progression CPU s %.5f, distinct incidences %zu\n",full,wider.size());
}
