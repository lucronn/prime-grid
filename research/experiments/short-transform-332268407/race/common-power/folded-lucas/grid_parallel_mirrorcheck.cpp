// Intersect the viewer's modular roots with both exact populations in 32 MiB windows.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <vector>

#ifdef NDEBUG
#error Enable the verification checks.
#endif

using Int = int64_t;
constexpr Int bound = 65536;
constexpr Int end_j = Int{1} << 33;
constexpr Int end_d = Int{1} << 27;
constexpr Int span = 6*end_d;
constexpr Int prefix_end = 1 << 20;

// Two bits per block of six, one each for 6k+1 and 6k+5.
struct Mask {
    std::vector<uint64_t> words;
    explicit Mask(Int length): words((length+191)/192) {}

    void add(Int x) {
        Int i = x/3;
        words[i/64] |= uint64_t{1} << (i%64);
    }
    bool has(Int x) const {
        Int i = x/3;
        return (words[i/64] >> (i%64)) & 1;
    }
    Int count() const {
        Int total = 0;
        for (auto word : words) total += __builtin_popcountll(word);
        return total;
    }
};

// Group the increasing prime multisets by all but the last prime.
// The prefix table finds the range of final primes within this window.
struct Products {
    std::vector<Int> primes;
    std::vector<int> prefix;
    Products(): prefix(bound+1) {
        std::vector<bool> composite(bound+1);
        for (Int p = 2; p <= bound; ++p) {
            if (!composite[p]) {
                for (Int v = p*p; v <= bound; v += p) composite[v] = true;
                if (p >= 5) primes.push_back(p);
            }
            prefix[p] = int(primes.size());
        }
    }

    void fill(Mask& out, Int lo, Int hi, Int base = 1, int first = 0) const {
        Int limit = hi/base;
        int start = first;
        if (lo > 0) start = std::max(first, prefix[std::min(bound, (lo-1)/base)]);
        int stop = prefix[std::min(bound, limit)];
        for (int i = start; i < stop; ++i) out.add(base*primes[i]-lo);
        for (int i = first; i < stop && primes[i]*primes[i] <= limit; ++i)
            fill(out, lo, hi, base*primes[i], i);
    }
};

struct Root {
    int q, residue, slot;
};

struct Counts {
    Int eligible = 0, excluded = 0, prefix_eligible = 0, prefix_excluded = 0;
    std::vector<int> hits;

    void apply(const Mask& mask, Int lo, Int hi, const std::vector<Root>& roots) {
        eligible += mask.count();
        if (lo == 0)
            for (Int x = 1; x < prefix_end; x += 2)
                if (x%3 && mask.has(x)) ++prefix_eligible;
        Mask marked(hi-lo+1);
        for (const auto& [q,r,slot] : roots) {
            Int first = lo + (r-lo%q+q)%q;
            Int local = 0;
            for (Int x = first; x <= hi; x += q) {
                if (!(x&1) || x%3 == 0 || !mask.has(x-lo)) continue;
                ++local;
                if (x < prefix_end && !marked.has(x-lo)) ++prefix_excluded;
                marked.add(x-lo);
            }
            hits[slot] += int(local);
        }
        excluded += marked.count();
    }

    void report(const char* family) const {
        std::printf("%s eligible %lld excluded %lld left %lld prefix %lld %lld\n", family,
                    (long long)eligible, (long long)excluded, (long long)(eligible-excluded),
                    (long long)prefix_eligible, (long long)prefix_excluded);
    }
};

int main(int argc, char** argv) {
    assert(argc == 3);
    std::clock_t start = std::clock();
    std::ifstream input(argv[1]);
    assert(input);
    std::vector<Root> smooth, gaussian;
    Counts a, b;
    int q, root, n;
    while (input >> q >> root >> n) {
        assert(2000000 < q && q < 4000000 && root > 0 && root < q-root);
        assert(n >= 0 && n <= 4);
        int slot = int(a.hits.size());
        a.hits.push_back(0);
        b.hits.push_back(0);
        smooth.push_back({q,root,slot});
        smooth.push_back({q,q-root,slot});
        for (int i=0; i<n; ++i) {
            int d;
            input >> d;
            assert(input && d > 0 && d < q);
            gaussian.push_back({q,d,slot});
        }
    }
    assert(input.eof() && smooth.size() == 2*67086 && gaussian.size() == 4*33605);
    Products products;
    for (Int lo = 0; lo < end_j; lo += span) {
        Int hi = std::min(end_j, lo+span)-1;
        Mask mask(hi-lo+1);
        products.fill(mask, lo, hi);
        if (lo == 0) {
            mask.add(1);
            Mask eligible(end_d);
            for (Int d = 1; d < end_d; d += 2)
                if (d%3 && mask.has(d) && mask.has(6*d+1)) eligible.add(d);
            b.apply(eligible, 0, end_d-1, gaussian);
            // Exactly 96 entries coprime to 6 below 289.
            mask.words[0] = 0;
            mask.words[1] &= ~((uint64_t{1} << 32)-1);
        }
        a.apply(mask, lo, hi, smooth);
    }
    a.report("smooth");
    b.report("gaussian");
    assert(a.eligible == 694031743 && a.prefix_eligible == 250420);
    assert(b.eligible == 6723555 && b.prefix_eligible == 151599);
    assert(a.prefix_excluded == 11516 && b.prefix_excluded == 6992);
    assert(a.excluded == 31643255 && b.excluded == 307738);
    std::ofstream output(argv[2]);
    for (size_t i = 0; i < a.hits.size(); ++i)
        output << a.hits[i] << " " << b.hits[i] << "\n";
    output.close();
    assert(output);
    std::printf("CPU s %.4f\n", double(std::clock()-start)/CLOCKS_PER_SEC);
}
