// Independent row-placement check on the public, sorted 40-bit z inventory.
#include <CommonCrypto/CommonDigest.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using U = uint32_t;
using W = uint64_t;
using Mask = uint16_t;
constexpr int spacing = 30030, rows = 13, limit = 1000000;
constexpr Mask all = (1 << rows)-1;
constexpr size_t count = 4093353;
constexpr char inventory[] = "ec6b21b0d6198ca82ab34bc21aa6dfbe4373159a76f505e37976b96b2fabc04c";
static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__);

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

std::string hex(const unsigned char* digest) {
    const char digits[] = "0123456789abcdef";
    std::string result;
    for (int i=0; i<CC_SHA256_DIGEST_LENGTH; ++i) {
        result += digits[digest[i] >> 4];
        result += digits[digest[i] & 15];
    }
    return result;
}

std::vector<int> primes() {
    std::vector<bool> composite(limit+1);
    std::vector<int> result;
    for (int q=2; q<=limit; ++q) {
        if (composite[q]) continue;
        result.push_back(q);
        if (q <= limit/q)
            for (int i=q*q; i<=limit; i+=q) composite[i] = true;
    }
    require(result.size()==78498 && result.back()==999983, "prime sieve");
    return result;
}

U power(U x, U exponent, U q) {
    U result = 1;
    while (exponent) {
        if (exponent & 1) result = W(result)*x % q;
        x = W(x)*x % q;
        exponent >>= 1;
    }
    return result;
}

// For q odd use P = 1 + 2^(2^22) z^(2^23). A zero residue must
// stay zero even when the reduced exponent vanishes.
struct Residue {
    U q, factor, exponent;
    explicit Residue(U prime) : q(prime), factor(power(2,(1u<<22)%(q-1),q)),
                                exponent((1u<<23)%(q-1)) {}

    U operator()(U x) const {
        if (!x || q==2) return 1;
        return (1 + W(factor)*power(x,exponent,q)) % q;
    }
};

int direct(W z, int q) {
    W v = z % q;
    v = v*v % q;
    v = 4*v*v % q;
    for (int i=0; i<21; ++i) v = v*v % q;
    return (v+1) % q;
}

Mask direct_rows(int p, int q, int step) {
    Mask result = all;
    for (int i=0; i<rows; ++i)
        for (int j=0; j<rows; ++j)
            if (i!=j && (p+(j-i)*step)%q==0) result &= ~(1u<<i);
    return result;
}

void last_obstruction(int q, W z, Mask mask) {
    const int p = direct(z,q);
    require(!(mask & direct_rows(p,q,spacing)), "last placement survived");
    for (int i=0; i<rows; ++i) {
        if (!(mask & (1u<<i))) continue;
        int hit = 0;
        for (int d=-i; d<rows-i; ++d) {
            if (d && (p+d*spacing)%q==0) {
                require(!hit, "multiple final offsets");
                hit = d;
            }
        }
        require(hit!=0, "missing final offset");
        // Move to an adjacent row inside the same line, avoiding P itself.
        int changed = hit+1;
        if (!changed || changed>=rows-i) changed = hit-1;
        if (!changed || changed < -i) changed = hit>0 ? -1 : 1;
        const int remainder = ((p+changed*spacing)%q+q)%q;
        require(changed>=-i && changed<rows-i && changed && remainder, "damaged offset");
        std::printf("last q %d z %llu row %d displacement %+d Pmod %d changed %+d remainder %d\n",
                    q,static_cast<unsigned long long>(z),i+1,hit,p,changed,remainder);
    }
}

// A positive displacement d excludes the first 13-d placements.
// A negative one excludes all but the first |d|. Union collisions.
void filter(int q, std::vector<W>& values, std::vector<Mask>& masks,
            std::vector<Mask>& blocked) {
    const Residue residue(q);
    for (int d=1; d<rows; ++d) {
        const int r = d*spacing % q;
        blocked[(q-r)%q] |= (1u << (rows-d))-1;
        blocked[r] |= all & ~((1u<<d)-1);
    }
    if (q<=100) {
        for (int x=0; x<q; ++x) {
            const int p = direct(x,q);
            require(int(residue(x))==p, "reduced power");
            const Mask valid = all ^ blocked[p];
            require(valid==direct_rows(p,q,spacing), "offset mask");
            if (q==17) {
                const int d = x ? 4 : 2;
                require(p==(x ? 2 : 1) && (p+d*spacing)%17==0, "forced neighbor");
                require((p+d*spacing+1)%17!=0 && !(valid & (1<<6)), "changed neighbor");
                require(valid==(x ? 0x1e00 : 0x1800), "row orientation");
            }
        }
    }
    std::vector<Mask> lookup;
    if (size_t(q) <= values.size()) {
        lookup.resize(q);
        for (int x=0; x<q; ++x) lookup[x] = all ^ blocked[residue(x)];
    }
    size_t used = 0;
    for (size_t i=0; i<values.size(); ++i) {
        const W z = values[i];
        const U x = z % q;
        const Mask valid = lookup.empty() ? all ^ blocked[residue(x)] : lookup[x];
        const Mask kept = masks[i] & valid;
        if (kept) {
            values[used] = z;
            masks[used++] = kept;
        }
    }
    // With no survivors the in-place compaction wrote nothing. Every
    // incoming row mask still describes the prefix ending just before q.
    if (!used)
        for (size_t i=0; i<values.size(); ++i) last_obstruction(q,values[i],masks[i]);
    values.resize(used);
    masks.resize(used);
    for (int d=1; d<rows; ++d) {
        const int r = d*spacing % q;
        blocked[(q-r)%q] = blocked[r] = 0;
    }
}

void report(int cut, const std::vector<W>& values, const std::vector<Mask>& masks) {
    CC_SHA256_CTX ctx;
    CC_SHA256_Init(&ctx);
    unsigned char buffer[10*4096], digest[CC_SHA256_DIGEST_LENGTH];
    size_t bytes = 0;
    std::array<U,rows> per_row{};
    for (size_t i=0; i<values.size(); ++i) {
        std::memcpy(buffer+bytes, &values[i], 8);
        std::memcpy(buffer+bytes+8, &masks[i], 2);
        bytes += 10;
        if (bytes==sizeof(buffer)) {
            CC_SHA256_Update(&ctx,buffer,bytes);
            bytes = 0;
        }
        for (U bits=masks[i]; bits; bits &= bits-1) ++per_row[__builtin_ctz(bits)];
    }
    CC_SHA256_Update(&ctx,buffer,bytes);
    CC_SHA256_Final(digest,&ctx);
    U total = 0;
    for (U n : per_row) total += n;
    std::printf("cut %d distinct %zu placements %u hash %s rows",cut,values.size(),total,
                hex(digest).c_str());
    for (U n : per_row) std::printf(" %u",n);
    std::puts("");
    std::fflush(stdout);
}

U digits(W z) {
    const long double logarithm = (1<<21)*(std::log10(4.L)+4*std::log10((long double)z));
    require(std::abs(logarithm-std::round(logarithm))>0.00001L, "height near integer");
    return U(logarithm)+1;
}

void run(const char* path) {
    std::vector<W> values(count);
    std::ifstream in(path,std::ios::binary);
    in.read(reinterpret_cast<char*>(values.data()),count*sizeof(W));
    require(in.good() && in.peek()==EOF, "inventory size");
    unsigned char digest[CC_SHA256_DIGEST_LENGTH];
    CC_SHA256(values.data(),count*sizeof(W),digest);
    require(hex(digest)==inventory, "inventory digest");
    require(values.front()==589415146570 && values.back()==640079089663, "endpoints");
    for (size_t i=1; i<count; ++i) require(values[i-1]<values[i], "unsorted inventory");
    std::printf("height %u %u\n",digits(values.front()),digits(values.back()));
    const auto qs = primes();
    std::vector<Mask> masks(count,all), blocked(limit+1);
    auto next = qs.begin();
    for (int cut : {17,43,100,1000,10000,100000,limit}) {
        while (next!=qs.end() && *next<=cut && !values.empty())
            filter(*next++,values,masks,blocked);
        report(cut,values,masks);
    }
    if (!values.empty()) {
        const W z = values.front();
        Mask verified = all;
        for (int q : qs) verified &= direct_rows(direct(z,q),q,spacing);
        require(verified==masks.front(), "direct example mismatch");
        std::printf("example z %llu digits %u row %d mask %u\n",
                    static_cast<unsigned long long>(z),digits(z),1+__builtin_ctz(verified),U(verified));
    }
}
} // namespace

int main(int argc, char** argv) {
    try {
        require(argc==2,"usage: prime_thirteen_four_grid_check live.bin");
        run(argv[1]);
    } catch (const std::exception& e) {
        std::fprintf(stderr,"%s\n",e.what());
        return 1;
    }
}
