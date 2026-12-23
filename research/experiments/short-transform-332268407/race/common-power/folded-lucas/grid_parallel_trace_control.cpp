// Independent ordinary prime sieve and signed-order control on the Proth grid.
// Use --ids for just the surviving flat indices, unsigned 32-bit little-endian.
#ifdef __APPLE__
#include <CommonCrypto/CommonDigest.h>
#else
#include <openssl/sha.h>
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <string>
#include <vector>

#ifdef NDEBUG
#error "Enable the control assertions."
#endif

using Word = uint32_t;
using Wide = uint64_t;
using Mask = std::vector<uint8_t>;
constexpr Word side = 1024;
constexpr Word labels = side*side;
constexpr Word origin = 402653185;
constexpr Word exponent = 332192810;
constexpr Word cutoff = 16411;
constexpr Word limit = 2000000;

static Word power(Wide base, Word e, Word p) {
    Wide result = 1;
    while (e) {
        if (e & 1) result = result*base % p;
        base = base*base % p;
        e >>= 1;
    }
    return Word(result);
}

static Mask primes() {
    Mask prime(limit+1,1);
    prime[0] = prime[1] = 0;
    for (Word p = 2; p*p <= limit; ++p)
        if (prime[p])
            for (Word n = p*p; n <= limit; n += p)
                prime[n] = 0;
    return prime;
}

static std::vector<Word> short_orders(const Mask& prime) {
    // For odd p different from 3, ord_p(9) divides (p-1)/2.
    std::vector<Word> order(limit+1,0);
    for (Word t = 1; t <= 512; ++t) {
        for (Word p = 1+2*t; p <= limit; p += 2*t)
            if (p > cutoff && prime[p] && !order[p] && power(9,t,p) == 1)
                order[p] = t;
    }
    return order;
}

// Solve 1 + 2^m (1+6x) (origin+6y) = 0 mod p for each x.
// Prefix products give all row inverses using one inversion for their product.
static void strike(Word p, Mask& alive, const Mask& original, std::vector<Word>& hits) {
    const Wide reciprocal = UINT64_MAX/p;
    auto reduce = [p,reciprocal](Wide value) -> Word {
        // For odd p this reciprocal is floor(2^64/p), at most one quotient low.
        Wide q = (__uint128_t(value)*reciprocal) >> 64;
        Wide r = value-q*p;
        return Word(r >= p ? r-p : r);
    };
    std::array<Word,side+1> prefix;
    prefix[0] = 1;
    for (Word x = 0; x < side; ++x) {
        Word value = reduce(Wide(prefix[x])*(1+6*x));
        prefix[x+1] = value ? value : prefix[x];
    }
    Word base = power(2,exponent,p);
    Word inv6 = power(6,p-2,p);
    Word shift = p-reduce(Wide(origin)*inv6);
    if (shift == p) shift = 0;
    Word back = p-power(reduce(Wide(prefix.back())*base),p-2,p);
    back = reduce(Wide(back)*inv6);
    hits.clear();
    for (Word x = side; x-- > 0;) {
        Word next = reduce(Wide(back)*(1+6*x));
        if (!next) continue;
        Word y = shift+reduce(Wide(back)*prefix[x]);
        if (y >= p) y -= p;
        back = next;
        for (; y < side; y += p) {
            Word id = x*side+y;
            alive[id] = 0;
            if (p > cutoff && original[id]) hits.push_back(id);
        }
    }
}

static bool diagonal(Word id, Word p) {
    Wide u = 1+6*(id/side), v = origin+6*(id%side);
    for (Word a = 1; a <= 8; ++a)
        if ((a*a*u+v)%p == 0 || (a*a*v+u)%p == 0) return true;
    return false;
}

static Mask pack(const Mask& alive) {
    Mask result;
    for (Word id = 0; id < labels; ++id)
        if (alive[id])
            for (Word shift = 0; shift < 32; shift += 8)
                result.push_back(uint8_t(id >> shift));
    return result;
}

static std::string digest(const Mask& bytes) {
    uint8_t hash[32];
#ifdef __APPLE__
    CC_SHA256(bytes.data(), CC_LONG(bytes.size()), hash);
#else
    SHA256(bytes.data(), bytes.size(), hash);
#endif
    const char* hex = "0123456789abcdef";
    std::string out;
    for (uint8_t byte : hash) {
        out += hex[byte >> 4];
        out += hex[byte & 15];
    }
    return out;
}

int main(int argc, char** argv) {
    const bool export_ids = argc == 2 && std::string(argv[1]) == "--ids";
    assert(argc == 1 || export_ids);
    const auto start = std::clock();
    const auto prime = primes();
    const auto order = short_orders(prime);
    Mask alive(labels,1), original, follow;
    std::vector<Word> hits, first(labels,0);
    Word diagonal_count = 0, ordinary_count = 0, orders = 0, witnesses = 0;
    for (Word p = 5; p <= limit; ++p) {
        if (!prime[p]) continue;
        strike(p, alive, original, hits);
        if (p == cutoff) original = follow = alive;
        if (p <= cutoff) continue;
        bool witness = std::any_of(hits.begin(),hits.end(),[p](Word id){return diagonal(id,p);});
        diagonal_count += witness;
        bool ordinary = ordinary_count < 43;
        ordinary_count += ordinary;
        if (witness || ordinary)
            for (Word id : hits) follow[id] = 0;
        if (!order[p]) continue;
        ++orders;
        if (hits.empty()) continue;
        ++witnesses;
        Word step = power(2,exponent,p);
        for (Word id : hits) {
            Wide h = Wide(1+6*(id/side))*(origin+6*(id%side));
            assert((step*(h%p)+1)%p == 0);
            if (!first[id] || order[p] < order[first[id]]) first[id] = p;
        }
    }
    const auto initial = pack(original);
    const auto next = pack(follow);
    const auto final_ids = pack(alive);
    assert(initial.size()/4 == 201647 && diagonal_count == 43);
    assert(next.size()/4 == 200822);
    assert(digest(next) == "ccf361c6c4e1c7168fe504dbd3a8cd57fa3ec4b3071eb83a0892a6e33db678d8");
    assert(final_ids.size()/4 == 134739);
    assert(digest(final_ids) == "f99a6c6f314d13f36a22e7ed0a459d7e1d352f3e2f8d57a0eb639a0d017db766");
    std::array<Word,513> count{}, after{};
    Word earliest = 513, earliest_id = labels;
    for (Word id = 0; id < labels; ++id) {
        if (!first[id]) continue;
        Word t = order[first[id]];
        ++count[t];
        after[t] += follow[id];
        if (t < earliest) {
            earliest = t;
            earliest_id = id;
        }
    }
    for (Word t = 1; t <= 512; ++t) {
        count[t] += count[t-1];
        after[t] += after[t-1];
    }
    assert(earliest == 14 && earliest_id == 66044 && first[earliest_id] == 16493);
    Word p = first[earliest_id];
    int trace = (power(3,earliest,p) == 1 ? 1 : -1)*int((p-1)/2);
    assert(power(3,earliest,p) == p-1 && trace == -8246);
    assert(count[512] == 902 && after[512] == 861);
    if (export_ids)
        return std::fwrite(final_ids.data(),1,final_ids.size(),stdout) == final_ids.size() ? 0 : 1;
    std::printf("cutoff 16411 survivors %zu sha256 %s\n",initial.size()/4,digest(initial).c_str());
    std::printf("follow-up survivors %zu sha256 %s\n",next.size()/4,digest(next).c_str());
    std::printf("cutoff 2000000 survivors %zu sha256 %s\n",final_ids.size()/4,digest(final_ids).c_str());
    std::printf("short-order primes %u, hitting original survivors %u\n",orders,witnesses);
    std::printf("first t=%u p=%u trace=%d id=%u\n",earliest,p,trace,earliest_id);
    for (Word t : {14,32,64,128,256,512})
        std::printf("through %u original %u after follow-ups %u\n",t,count[t],after[t]);
    std::printf("CPU seconds %.4f\n",double(std::clock()-start)/CLOCKS_PER_SEC);
}
