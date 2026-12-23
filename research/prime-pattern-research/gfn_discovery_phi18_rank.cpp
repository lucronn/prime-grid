// Count bases reachable from a bounded number of multiplicative generators.
// Build with clang++ -O2 -std=c++17, then run the binary without arguments.
#include <algorithm>
#include <cassert>
#include <functional>
#include <iostream>
#include <map>
#include <vector>

namespace {
constexpr int low = 88569847, high = 96768929, width = high-low;
constexpr int quota = 1545390;
// Raw count at the heuristic retention in gfn_discovery_phi18.py.
constexpr int modeled_raw = 5340739;
constexpr int root = 9837;
static_assert(root*root<=high && (root+1)*(root+1)>high);

struct Count {
    int all = 0;
    int selected = 0;
    void add(int b) {
        ++all;
        selected += b%11>=2 && b%11<=9;
    }
};

std::vector<int> primes() {
    // Larger primes occur in at most one base each. Recover their total
    // from the count of numbers with no prime above sqrt(high).
    std::vector<bool> seen(width+1);
    std::vector<int> result;
    for (int p=2; p<=width; ++p) {
        if (seen[p]) continue;
        result.push_back(p);
        if (p<=width/p)
            for (int j=p*p; j<=width; j+=p) seen[j] = true;
    }
    return result;
}

void products(const std::vector<int>& prime, int start, int x, Count& count) {
    // The first prime is the largest. The tail has nondecreasing factors.
    if (x>=low) count.add(x);
    const int limit = high/x;
    for (int j=start; j<int(prime.size()) && prime[j]<=limit; ++j)
        products(prime,j,x*prime[j],count);
}

struct Coverage {
    int total;
    int smooth = 0;
    std::map<int,int,std::greater<int>> frequency;

    // At most r prime columns are needed to span the columns being tested.
    int capacity(int r) const {
        int covered = smooth;
        for (auto [hits, count] : frequency) {
            int used = std::min(r,count);
            covered += hits*used;
            r -= used;
            if (!r) break;
        }
        return std::min(total,covered);
    }

    int needed(int wanted) const {
        int missing = wanted-smooth, columns = 0;
        for (auto [hits, count] : frequency) {
            if (missing<=0) break;
            int used = std::min(count,(missing+hits-1)/hits);
            columns += used;
            missing -= hits*used;
        }
        assert(missing<=0);
        return columns;
    }
};

void report(bool selected, const std::vector<int>& prime, const std::vector<Count>& by_largest,
            const std::vector<Count>& multiples) {
    auto read = [selected](Count c) { return selected ? c.selected : c.all; };
    Coverage coverage{selected ? 5962970 : width+1, 0, {}};
    int singles = coverage.total;
    for (int j=0; j<int(prime.size()); ++j) {
        if (prime[j]<=root) {
            coverage.smooth += read(by_largest[j]);
        } else {
            const int hits = read(multiples[j]);
            if (hits) ++coverage.frequency[hits];
            singles -= hits;
        }
    }
    // Two primes > root cannot divide the same base. Hence the remainder
    // consists of bases with one prime > width, all in different columns.
    singles -= coverage.smooth;
    assert(singles>0);
    coverage.frequency[1] += singles;
    std::cout << (selected ? "witness 11" : "unrestricted") << '\n';
    // Take columns in descending order. For any represented row the
    // largest prime has a nonzero entry where all earlier columns vanish.
    // It must be a pivot. The largest-prime bins are disjoint.
    Coverage leading = coverage;
    leading.smooth = 0;
    for (Count c : by_largest) {
        if (read(c)) ++leading.frequency[read(c)];
    }
    int buckets = 0, rows = 0;
    for (auto [hits, count] : leading.frequency) {
        buckets += count;
        rows += hits*count;
    }
    assert(rows==coverage.total && buckets==(selected ? 1608463 : 1970782));
    assert(leading.capacity(119)==(selected ? 373542 : 560656));
    assert(leading.capacity(5350)==(selected ? 2575878 : 3652751));
    for (int target : {quota, modeled_raw}) {
        const int rank = leading.needed(target);
        assert(leading.capacity(rank-1)<target && leading.capacity(rank)>=target);
    }
    assert(leading.needed(quota)==(selected ? 1135 : 520));
    assert(leading.needed(modeled_raw)==(selected ? 986232 : 51396));
    std::cout << "largest prime buckets, bases, rank119, rank5350, "
              << "rank lower bounds for quota and modeled raw "
              << buckets << ' ' << rows << ' ' << leading.capacity(119) << ' '
              << leading.capacity(5350) << ' ' << leading.needed(quota)
              << ' ' << leading.needed(modeled_raw) << '\n';
    // Independent relaxation: leave all smooth rows free, then count all
    // multiples of the largest columns above y, allowing double-counting.
    std::cout << "y smooth rank119 rank5350 minimum_rank_for_quota\n";
    int j = int(by_largest.size())-1;
    int best = coverage.total, threshold = root, required = 0;
    for (int y=root; y>=500; --y) {
        if (j>=0 && prime[j]>y) {
            coverage.smooth -= read(by_largest[j]);
            ++coverage.frequency[read(multiples[j])];
            --j;
        }
        if (y==root || y==3072 || y==2048 || y==1536 || y==1024 || y==512) {
            std::cout << y << ' ' << coverage.smooth << ' ' << coverage.capacity(119)
                      << ' ' << coverage.capacity(5350) << ' ' << coverage.needed(quota) << '\n';
        }
        if (y==root && selected) {
            assert(coverage.capacity(5350)==2698466);
            std::cout << "relaxed rank for modeled raw " << coverage.needed(modeled_raw) << '\n';
        }
        if (coverage.capacity(119)<best) {
            best = coverage.capacity(119);
            threshold = y;
        }
        required = std::max(required,coverage.needed(quota));
    }
    std::cout << "rank119 ceiling, y, required rank " << best << ' ' << threshold
              << ' ' << required << '\n';
    assert(best==(selected ? 971212 : 1399691));
    assert(required==(selected ? 495 : 158));
}
} // namespace

int main() {
    const auto prime = primes();
    std::vector<Count> by_largest, multiples(prime.size());
    Count total;
    for (int b=low; b<=high; ++b) total.add(b);
    assert(total.all==width+1 && total.selected==5962970);
    for (int j=0; j<int(prime.size()); ++j) {
        const int p = prime[j];
        if (p<=root) {
            // Limit all later factors to p by generating tails from 2
            // through p in nondecreasing order.
            std::vector<int> tail(prime.begin(), prime.begin()+j+1);
            by_largest.emplace_back();
            products(tail,0,p,by_largest.back());
        }
        if (p>500)
            for (int x=((low+p-1)/p)*p; x<=high; x+=p) multiples[j].add(x);
    }
    for (bool selected : {false,true}) report(selected,prime,by_largest,multiples);
}
