// Sieve the exponent pairs of 1+36*(3^r 2^v)^4 by short strips.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <numeric>
#include <vector>

#ifdef NDEBUG
#error Keep assertion checks enabled.
#endif

using U = std::uint64_t;
using I = std::int64_t;
using Mask = std::vector<unsigned char>;

constexpr int height = 83048203, center = (height + 1)/2;
constexpr int last = 52397582, rows = 15601, rise = 4563;
constexpr int width = (last - 1)/rows + 1, cutoff = 1000000;
constexpr U lower = 5395326771760153551ULL;
constexpr I low = 1295635035169, high = 1295635067743;
constexpr int entries = (high - low)/2 + 1;

int floor_beta(int r) {
    __uint128_t value = __uint128_t(r)*lower;
    assert((value >> 64) == ((value + r) >> 64));
    return int(value >> 64);
}

struct Row {
    int y, k, split, count;
};

std::vector<Row> make_rows() {
    std::vector<Row> result;
    for (int y = 1; y <= rows; ++y) {
        int k = floor_beta(y);
        int count = (last - y)/rows + 1;
        int lo = 0, hi = count;
        while (lo < hi) {
            int mid = (lo + hi)/2;
            if (floor_beta(y + rows*mid) == k + rise*mid)
                lo = mid + 1;
            else
                hi = mid;
        }
        assert(lo > 0 && floor_beta(y + rows*(lo - 1)) == k + rise*(lo - 1));
        if (lo < count)
            assert(floor_beta(y + rows*lo) == k + rise*lo - 1);
        result.push_back({y, k, lo, count});
    }
    return result;
}

std::vector<int> primes() {
    constexpr int bound = 1140000;
    static_assert(I(bound)*bound > high && bound >= cutoff);
    Mask composite(bound + 1);
    std::vector<int> result;
    for (int p = 2; p <= bound; ++p) {
        if (composite[p]) continue;
        result.push_back(p);
        if (p <= bound/p)
            for (int j = p*p; j <= bound; j += p) composite[j] = 1;
    }
    return result;
}

I inverse(I a, I modulus) {
    I b = modulus, u = 1, v = 0;
    while (b) {
        I q = a/b;
        a -= q*b;
        u -= q*v;
        std::swap(a, b);
        std::swap(u, v);
    }
    assert(a == 1);
    return u < 0 ? u + modulus : u;
}

void strike(unsigned char *mask, int lo, int hi, I first, I step, unsigned char flag) {
    if (first < lo) first += (lo - first + step - 1)/step*step;
    for (I x = first; x < hi; x += step) mask[x] |= flag;
}

void exponent_screen(const std::vector<Row> &grid, const std::vector<int> &small,
                     Mask &mask) {
    std::vector<I> remaining(entries);
    std::vector<std::vector<I>> factors(entries);
    for (int i = 0; i < entries; ++i) remaining[i] = low + 2*i;
    for (int p : small) {
        if (p == 2) continue;
        I first = (p - low%p)%p;
        if (first%2) first += p;
        for (int i = first/2; i < entries; i += p) {
            factors[i].push_back(p);
            do remaining[i] /= p; while (remaining[i]%p == 0);
        }
    }
    for (int i = 0; i < entries; ++i)
        if (remaining[i] > 1) factors[i].push_back(remaining[i]);

    Mask seen(entries);
    for (const Row &row : grid) {
        auto line = &mask[(row.y - 1)*width];
        for (int carry = 0; carry <= 1; ++carry) {
            int lo = carry ? row.split : 0;
            int hi = carry ? row.count : row.split;
            if (lo == hi) continue;
            I offset = center - row.k + carry;
            I determinant = 2*rows*offset + rise*(2*row.y + 1);
            assert(low <= determinant && determinant <= high && determinant%2);
            int index = (determinant - low)/2;
            assert(!seen[index]);
            seen[index] = 1;
            for (I p : factors[index]) {
                I first = rows%p == 0
                    ? offset*inverse(rise, p)%p
                    : (p - (2*row.y + 1)*inverse(2*rows, p)%p)%p;
                assert((2*(rows*first + row.y) + 1)%p == 0);
                assert((offset - rise*first)%p == 0);
                strike(line, lo, hi, first, p, 1);
            }
        }
    }
    assert(std::count(seen.begin(), seen.end(), 1) == entries);
}

U power(U a, int e, U p) {
    U x = 1;
    for (; e; e >>= 1) {
        if (e & 1) x = x*a%p;
        a = a*a%p;
    }
    return x;
}

void trial_screen(const std::vector<Row> &grid, const std::vector<int> &small,
                  Mask &mask) {
    std::vector<int> stamp(cutoff + 1), first(cutoff + 1);
    int used = 0;
    for (int p : small) {
        if (p > cutoff) break;
        if (p%12 != 1) continue;
        ++used;
        U half = (p + 1)/2;
        U step = power(3, 4*rows, p)*power(half, 4*rows + 8*rise, p)%p;
        int period = width;
        U value = 1;
        for (int x = 0; x < width; ++x) {
            if (stamp[value] == p) {
                assert(value == 1);
                period = x;
                break;
            }
            first[value] = x;
            stamp[value] = p;
            value = value*step%p;
        }
        U advance[] = {16*power(81, p - 2, p)%p, 4096*power(81, p - 2, p)%p};
        U inv256 = power(half, 8, p);
        U target = p - power(half, 4*height, p)*power(36, p - 2, p)%p;
        int previous = 0;
        for (const Row &row : grid) {
            auto line = &mask[(row.y - 1)*width];
            target = target*advance[row.k - previous]%p;
            previous = row.k;
            if (stamp[target] == p)
                strike(line, 0, row.split, first[target], period, 2);
            if (row.split == row.count) continue;
            U other = target*inv256%p;
            if (stamp[other] == p)
                strike(line, row.split, row.count, first[other], period, 2);
        }
    }
    std::printf("Trial primes used %d\n", used);
}

int main(int argc, char **argv) {
    assert(argc == 2);
    auto start = std::clock();
    auto grid = make_rows();
    auto small = primes();
    Mask mask(rows*width);
    exponent_screen(grid, small, mask);
    auto middle = std::clock();
    trial_screen(grid, small, mask);
    auto finish = std::clock();
    int counts[4] = {};
    for (const Row &row : grid) {
        for (int x = 0; x < row.count; ++x)
            ++counts[mask[(row.y - 1)*width + x]];
    }
    assert(std::accumulate(counts, counts + 4, 0) == last);
    std::printf("Neither, exponent only, trial only, both %d %d %d %d\n",
                counts[0], counts[1], counts[2], counts[3]);
    std::printf("Exponent and trial CPU seconds %.4f %.4f\n",
                double(middle - start)/CLOCKS_PER_SEC, double(finish - middle)/CLOCKS_PER_SEC);
    std::ofstream output(argv[1], std::ios::binary);
    output.write(reinterpret_cast<const char *>(mask.data()), mask.size());
    output.close();
    assert(output);
}
