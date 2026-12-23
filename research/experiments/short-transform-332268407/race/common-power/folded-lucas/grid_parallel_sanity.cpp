// Reconstruct the entire norm mask by colliding residues of two squares.
// Time a separate consecutive Proth sieve as a simple screening baseline.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <vector>

using Wide = int64_t;
using Mask = std::vector<uint8_t>;
constexpr int side = 1024;
constexpr int count = side*side;
constexpr int m = 166096406;
constexpr int cutoff = 2000000;

static std::vector<int> primes() {
    std::vector<bool> composite(cutoff+1);
    std::vector<int> out;
    for (int p = 2; p <= cutoff; ++p) {
        if (composite[p]) continue;
        for (Wide k = Wide(p)*p; k <= cutoff; k += p) composite[k] = true;
        if (p > 3) out.push_back(p);
    }
    return out;
}

static Wide pow2(int exponent, int p) {
    Wide result = 1;
    for (int bit = 30; bit >= 0; --bit) {
        result = result*result % p;
        if ((exponent >> bit) & 1) result = (2*result) % p;
    }
    return result;
}

static Mask consecutive() {
    Mask alive(count, 1);
    for (int p : primes()) {
        Wide inv = pow2(p-1-(2*m)%(p-1), p);
        Wide sixth = ((p%6 == 1 ? 5LL : 1LL)*p+1)/6;
        // 1 + 2^(2m) (1 + 6(count + j)) = 0 mod p.
        int start = (p-((1+inv)*sixth+count)%p)%p;
        for (int j = start; j < count; j += p) alive[j] = 0;
    }
    return alive;
}

static Mask norm_by_collision() {
    Mask alive(count, 1);
    std::vector<int> head(cutoff, -1);
    std::array<int, side> previous, key;
    for (int p : primes()) {
        Wide r = pow2(m, p);
        for (int x = 0; x < side; ++x) {
            Wide a = (1+r*(3+6*x)) % p;
            key[x] = a*a % p;
            previous[x] = head[key[x]];
            head[key[x]] = x;
        }
        for (int y = 0; y < side; ++y) {
            Wide v = 1+6*y;
            int target = ((p-r)*v*v) % p;
            for (int x = head[target]; x != -1; x = previous[x])
                alive[x*side+y] = 0;
        }
        for (int residue : key) head[residue] = -1;
    }
    return alive;
}

static void save(const char* path, const Mask& alive) {
    std::ofstream file(path, std::ios::binary);
    file.write(reinterpret_cast<const char*>(alive.data()), alive.size());
    file.close();
    assert(file);
}

int main(int argc, char** argv) {
    assert(argc == 3);
    Mask baseline;
    std::array<double, 5> times;
    for (double& time : times) {
        auto start = std::clock();
        Mask fresh = consecutive();
        time = double(std::clock()-start)/CLOCKS_PER_SEC;
        if (baseline.empty()) baseline = fresh;
        assert(baseline == fresh);
    }
    std::sort(times.begin(), times.end());
    std::printf("Consecutive sieve with setup, median %.3f ms\n", 1000*times[2]);
    save(argv[1], baseline);
    save(argv[2], norm_by_collision());
}
