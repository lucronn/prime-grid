/*
 * Independent check of the m=11 affine grid. Build with C++17.
 *   c++ -O3 -std=c++17 verify.cpp -o /tmp/verify-grid
 *   nice -n 19 /tmp/verify-grid
 * Use --record only when creating verify.json for the first time.
 */
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <iterator>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#ifdef __APPLE__
#include <CommonCrypto/CommonDigest.h>
#else
#include <openssl/sha.h>
#endif

using U = std::uint64_t;
using Wide = unsigned __int128;
using Hit = std::pair<U,U>;
constexpr U depth = 11;
constexpr U torsion = 1ULL << (depth+2);
constexpr U limit = 1ULL << 42;
constexpr U start = 1200001;
constexpr U stride = 6;
constexpr U count = 128;

U mul(U x, U y, U modulus) {
    return Wide(x)*y % modulus;
}

U power(U base, U exponent, U modulus) {
    U result = 1;
    for (; exponent; exponent >>= 1) {
        if (exponent & 1) result = mul(result,base,modulus);
        base = mul(base,base,modulus);
    }
    return result;
}

// The first seven prime bases are deterministic below 341,550,071,728,321.
bool prime(U n) {
    static_assert(limit < 341550071728321ULL);
    if (n < 2) return false;
    constexpr std::array<U,7> bases = {2,3,5,7,11,13,17};
    for (U base : bases) {
        if (n%base == 0) return n == base;
    }
    U odd = n-1;
    while (!(odd & 1)) odd >>= 1;
    for (U base : bases) {
        U v = power(base,odd,n);
        if (v == 1 || v == n-1) continue;
        U exponent = odd;
        while (exponent < (n-1)/2 && v != n-1) {
            exponent <<= 1;
            v = mul(v,v,n);
        }
        if (v != n-1) return false;
    }
    return true;
}

std::vector<U> eligible_primes() {
    // For alpha=a+b*omega, 4q=(2+Fh)^2+3(Fb)^2 with h=2a-b.
    // Conjugation makes b positive. b=0 gives a square. Since
    // 2 sqrt(limit)=512 F we have |h|<=512 and b<=295.
    static_assert(torsion==8192 && limit==(1ULL<<42));
    std::vector<U> result;
    for (std::int64_t b=1; b<=295; ++b) {
        for (std::int64_t h=-512+(b&1); h<=512; h+=2) {
            const std::int64_t x = 2 + std::int64_t(torsion)*h;
            const std::int64_t y = std::int64_t(torsion)*b;
            const U q = (x*x + 3*y*y)/4;
            if (q<=limit && prime(q)) result.push_back(q);
        }
    }
    std::sort(result.begin(),result.end());
    if (std::adjacent_find(result.begin(),result.end()) != result.end())
        throw std::runtime_error("unexpected repeated norm");
    return result;
}

bool divides(U t, U q) {
    // At q>3 the homogeneous duplication map has no common zero.
    // Its reduction therefore ignores any cancellation at 2 or 3.
    U x=t%q, z=1;
    for (U step=0; step<depth; ++step) {
        const U x3 = mul(mul(x,x,q),x,q);
        const U z3 = mul(mul(z,z,q),z,q);
        x = mul(x, x3 + 8*(q-z3),q);
        z = mul(4*z, x3+z3,q);
        if (!x && !z) throw std::runtime_error("bad projective point");
    }
    const U a = (mul(x,x,q)+2*mul(z,z,q)) % q;
    const U b = mul(2*z,x+z,q);
    return (Wide(a)*a + Wide(b)*b + Wide(a)*(q-b)) % q == 0;
}

void append(std::vector<unsigned char>& bytes, U value) {
    for (int i=0; i<8; ++i) bytes.push_back((value >> (8*i)) & 255);
}

std::string digest(const std::vector<unsigned char>& bytes) {
    unsigned char hash[32];
#ifdef __APPLE__
    CC_SHA256(bytes.data(),static_cast<CC_LONG>(bytes.size()),hash);
#else
    SHA256(bytes.data(),bytes.size(),hash);
#endif
    std::string result;
    for (unsigned char byte : hash) {
        constexpr char hex[] = "0123456789abcdef";
        result += hex[byte>>4];
        result += hex[byte&15];
    }
    return result;
}

int main(int argc, char** argv) {
    const bool record = argc==2 && std::string(argv[1])=="--record";
    if (argc!=1 && !record) throw std::runtime_error("use --record or no arguments");
    const auto primes = eligible_primes();
    std::vector<Hit> hits;
    std::vector<unsigned char> prime_bytes, hit_bytes;
    for (U q : primes) {
        append(prime_bytes,q);
        for (U i=0; i<count; ++i) {
            U t = start + stride*i;
            if (divides(t,q)) hits.emplace_back(t,q);
        }
    }
    std::sort(hits.begin(),hits.end());
    std::vector<U> rejected;
    for (const auto& [t,q] : hits) {
        append(hit_bytes,t);
        append(hit_bytes,q);
        if (rejected.empty() || rejected.back()!=t) rejected.push_back(t);
    }
    std::ostringstream summary;
    summary << "  \"m\": " << depth << ", \"F\": " << torsion
            << ", \"limit\": " << limit << ", \"b\": 1,\n"
            << "  \"start\": " << start << ", \"step\": " << stride
            << ", \"count\": " << count << ",\n"
            << "  \"prime_count\": " << primes.size() << ",\n"
            << "  \"primes_sha256\": \"" << digest(prime_bytes) << "\",\n"
            << "  \"hit_count\": " << hits.size() << ",\n"
            << "  \"hits_sha256\": \"" << digest(hit_bytes) << "\",\n"
            << "  \"rejected\": " << rejected.size()
            << ", \"survivors\": " << count-rejected.size();
    std::ostringstream report;
    report << "{\n" << summary.str() << ",\n  \"hits\": [";
    for (std::size_t i=0; i<hits.size(); ++i) {
        if (i) report << ',';
        report << "\n    [" << hits[i].first << ", " << hits[i].second << ']';
    }
    report << "\n  ]\n}\n";
    if (record) {
        FILE* file = std::fopen("verify.json","wx");
        if (!file) throw std::runtime_error("verify.json exists or is not writable");
        if (std::fputs(report.str().c_str(),file)<0 || std::fclose(file)!=0)
            throw std::runtime_error("failed to write verify.json");
    }
    std::ifstream input("verify.json");
    const std::string expected(std::istreambuf_iterator<char>{input},{});
    if (expected!=report.str()) throw std::runtime_error("verification record differs");
    std::cout << "{\n" << summary.str() << "\n}\n";
}
