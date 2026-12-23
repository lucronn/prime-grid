// Strike 62 rows at once, using the unique factorization a = low * high.
// The caller packs each low's valid high prefix contiguously, in increasing order.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <vector>

using std::uint16_t;
using std::uint32_t;
using std::uint64_t;

template <typename T>
bool read_block(std::vector<T>& data) {
    return std::fread(data.data(), sizeof(T), data.size(), stdin) == data.size();
}

struct Modulus {
    uint32_t p;
    uint64_t reciprocal;

    explicit Modulus(uint32_t prime)
        : p(prime), reciprocal(std::numeric_limits<uint64_t>::max()/p) {}

    uint32_t reduce(uint64_t value) const {
        const uint64_t quotient = (__uint128_t(value)*reciprocal) >> 64;
        const uint64_t rem = value - quotient*p;
        return uint32_t(rem < p ? rem : rem-p);
    }

    uint32_t multiply(uint32_t a, uint32_t b) const {
        return reduce(uint64_t(a)*b);
    }

    // One Fermat inversion for the entire vector. Zero inputs map to zero.
    void invert(std::vector<uint32_t>& values, std::vector<uint32_t>& prefix) const {
        uint32_t product = 1;
        for (size_t i = 0; i < values.size(); ++i) {
            prefix[i] = product;
            if (values[i]) product = multiply(product, values[i]);
        }
        uint32_t inv = 1;
        for (uint32_t exp = p-2; exp; exp >>= 1) {
            if (exp & 1) inv = multiply(inv, product);
            product = multiply(product, product);
        }
        for (size_t i = values.size(); i-- > 0;) {
            if (!values[i]) continue;
            const uint32_t old = values[i];
            values[i] = multiply(inv, prefix[i]);
            inv = multiply(inv, old);
        }
    }
};

int main() {
    uint32_t header[5];
    if (std::fread(header, sizeof(uint32_t), 5, stdin) != 5) return 1;
    const auto [nlow, nhigh, width, rows, count] = header;
    if (nlow != 252 || nhigh != 13163 || width != 920562 || rows != 62) return 2;
    std::vector<uint32_t> low(nlow), offsets(nlow+1);
    std::vector<uint64_t> high(nhigh), alive(width);
    if (!read_block(low) || !read_block(high) || !read_block(alive)) return 3;
    if (!low[0] || !std::is_sorted(low.begin(), low.end()) ||
        !std::is_sorted(high.begin(), high.end())) return 4;
    for (uint32_t i = 0; i < nlow; ++i) {
        const uint64_t limit = (uint64_t(1)<<35)/low[i];
        const auto stop = std::upper_bound(high.begin(), high.end(), limit);
        offsets[i+1] = offsets[i] + uint32_t(stop-high.begin());
    }
    if (offsets.back() != width) return 5;

    std::vector<uint16_t> heads(1<<20), next(nhigh);
    std::vector<uint32_t> record(rows+1), inverses(rows+nlow), prefix(rows+nlow);
    for (uint32_t j = 0; j < count; ++j) {
        if (!read_block(record)) return 6;
        const uint32_t p = record[0];
        if (p <= 65536 || p >= heads.size()) return 7;
        const Modulus mod(p);
        for (uint32_t r = 0; r < rows; ++r) {
            const uint32_t c = record[r+1];
            if (c >= p) return 8;
            inverses[r] = c ? p-c : 0;
        }
        std::copy(low.begin(), low.end(), inverses.begin()+rows);
        mod.invert(inverses, prefix);

        // Reverse insertion keeps each collision list sorted. A zero coefficient
        // looks up bucket zero, which is empty because high is 70-smooth.
        std::fill_n(heads.begin(), p, uint16_t(nhigh));
        for (uint32_t h = nhigh; h-- > 0;) {
            const uint32_t residue = mod.reduce(high[h]);
            next[h] = heads[residue];
            heads[residue] = uint16_t(h);
        }
        for (uint32_t i = 0; i < nlow; ++i) {
            const uint32_t length = offsets[i+1]-offsets[i];
            uint64_t* strip = alive.data()+offsets[i];
            for (uint32_t r = 0; r < rows; ++r) {
                const uint32_t target = mod.multiply(inverses[r], inverses[rows+i]);
                for (uint16_t h = heads[target]; h < length; h = next[h]) {
                    strip[h] &= ~(uint64_t(1)<<r);
                }
            }
        }
    }
    return std::fwrite(alive.data(), sizeof(uint64_t), width, stdout) == width ? 0 : 9;
}
