// Full-size exact control for the 8M parity lift and folded checksum.
// Independent of the GPU transforms. Run by dense.py, single core.
#include <gmpxx.h>
#include <openssl/sha.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <vector>

using S = __int128;
using U = unsigned __int128;
using Limb = mp_limb_t;
using Digits = std::vector<int64_t>;
using Buckets = std::vector<Limb>;
constexpr unsigned p = 337223773, n = 1<<23, b = 1<<16;
constexpr int64_t q = 4194287, u = 4124363;
constexpr int64_t m31 = (1LL<<31)-1, m61 = (1LL<<61)-1;
constexpr S product = S(m31)*m61;
static_assert(sizeof(Limb)==8 && std::endian::native==std::endian::little);

void require(bool ok, const char* label) {
    if (!ok) throw std::runtime_error(label);
}

unsigned phase(unsigned index) { return (-p*index) & (n-1); }
unsigned start(unsigned i) { return (uint64_t(p)*i+n-1)/n; }

int64_t reduce(S x) {
    int64_t r = x % q;
    return r < 0 ? r+q : r;
}

void printHash(const mpz_class& x) {
    size_t length = (p+7)/8;
    require(x>0 && mpz_sizeinbase(x.get_mpz_t(), 2)<=p, "invalid register");
    std::vector<unsigned char> bytes(length);
    size_t count = 0;
    mpz_export(bytes.data(), &count, 1, 1, 1, 0, x.get_mpz_t());
    require(count == length, "expected a dense full-width value");
    unsigned char digest[SHA256_DIGEST_LENGTH];
    SHA256(bytes.data(), count, digest);
    for (auto byte : digest) std::printf("%02x", byte);
}

// Map each centered digit d_i to r=-ip mod n. Then
// d_i*d_j contributes at phase r+s if r+s<n and twice at r+s-n otherwise.
Digits input() {
    mpz_class x;
    mpz_ui_pow_ui(x.get_mpz_t(), 3, 1UL<<28);
    x %= (mpz_class(1)<<p)-1;
    std::printf("{\"x28\":\"");
    printHash(x);
    Digits d(n);
    int64_t carry = 0;
    for (unsigned i=0; i<n; ++i) {
        const unsigned pos = start(i), bits = start(i+1)-pos;
        const int64_t radix = 1LL<<bits;
        const U wide = (U(mpz_getlimbn(x.get_mpz_t(), pos/64+1))<<64)
                       + mpz_getlimbn(x.get_mpz_t(), pos/64);
        int64_t value = int64_t((wide>>(pos%64)) & (radix-1)) + carry;
        carry = value >= radix/2;
        d[phase(i)] = value - carry*radix;
    }
    d[0] += carry;
    return d;
}

// Exact linear convolution by Kronecker substitution. Every coefficient
// has absolute value at most n*(2^40+1)^2 < 2^104. Use signed 128-bit
// slots and explicitly propagate the borrow out of negative coefficients.
std::vector<S> fullSquare(const Digits& d) {
    std::vector<Limb> input(2*n), output(4*n);
    int sign = d.back() < 0 ? -1 : 1;
    require(d.back()!=0, "zero top digit");
    int borrow = 0;
    for (unsigned r=0; r<n; ++r) {
        S v = sign*d[r]-borrow;
        input[2*r] = Limb(v);
        input[2*r+1] = Limb(U(v)>>64);
        borrow = v<0;
    }
    require(!borrow, "negative input");
    mpn_sqr(output.data(), input.data(), input.size());
    std::vector<Limb>().swap(input);
    std::vector<S> c(n);
    for (unsigned k=0; k<2*n; ++k) {
        U v = (U(output[2*k+1])<<64) + output[2*k];
        S coefficient = S(v + borrow);
        borrow = coefficient<0;
        c[k % n] += (k<n ? 1 : 2)*coefficient;
    }
    require(!borrow, "negative square");
    return c;
}

template<typename T>
Buckets fold(const std::vector<T>& a) {
    Buckets sums(b);
    for (unsigned j=n/b; j-- > 0;) {
        for (unsigned k=0; k<b; ++k)
            sums[k] = reduce(S(sums[k])*u + a[j*b+k]);
    }
    return sums;
}

Buckets foldedSquare(const Digits& d) {
    auto a = fold(d);
    Buckets result(2*b);
    // b*(q-1)^2 < 2^60. Each ordinary product coefficient fits a limb.
    mpn_sqr(result.data(), a.data(), b);
    for (unsigned k=0; k<b; ++k)
        result[k] = reduce(S(result[k])+u*S(result[k+b]));
    result.resize(b);
    return result;
}

// The GPU reconstructs from two residues and the parity of the one
// unwrapped diagonal at even phase. Record the true errors for the audit.
// Only the lifted values go into the decoder.
using Errors = std::map<unsigned, int>;

Errors encode(std::vector<S>& c, const Digits& d) {
    constexpr int64_t inverse = (1LL<<31)+1;
    static_assert(S(inverse)*m31 % m61 == 1);
    unsigned parityChanges = 0, unflagged = 0, flagged = 0;
    Errors actual;
    for (unsigned r=0; r<n; ++r) {
        int64_t a = c[r]%m31, h = c[r]%m61;
        if (a<0) a+=m31;
        int64_t y = (S(h-a)*inverse)%m61;
        if (y>m61/2) y-=m61;
        if (y< -m61/2) y+=m61;
        const int parity = r%2 ? 0 : d[r/2]&1;
        require((c[r]&1) == parity, "diagonal parity mismatch");
        if ((a ^ y ^ parity) & 1) {
            y += y<0 ? m61 : -m61;
            ++parityChanges;
        }
        bool guard = std::abs(y>>32) >= 0x1e000000;
        flagged += guard;
        S decoded = S(y)*m31+a;
        if (decoded!=c[r]) {
            require(c[r]-decoded == 2*product || c[r]-decoded == -2*product, "unexpected wrap");
            actual[r] = c[r] > decoded ? 1 : -1;
            unflagged += !guard;
        }
        c[r] = decoded;
    }
    std::printf("\",\"parity_changes\":%u,\"wraps\":%zu,\"flagged\":%u,\"missed_by_guard\":%u",
                parityChanges, actual.size(), flagged, unflagged);
    return actual;
}

Errors decode(const Buckets& expected, const std::vector<S>& c) {
    std::map<int64_t, std::pair<unsigned,int>> single;
    int64_t weight = 1;
    for (unsigned j=0; j<n/b; ++j) {
        for (int sign : {-1,1})
            require(single.emplace(reduce(sign*2*product*weight), std::pair{j, sign}).second,
                    "ambiguous single-error code");
        weight = weight*u % q;
    }
    require(weight==2, "bad root");
    auto got = fold(c);
    Errors corrections;
    for (unsigned k=0; k<b; ++k) {
        if (expected[k] == got[k]) continue;
        auto it = single.find(reduce(S(expected[k])-got[k]));
        require(it != single.end(), "retry with larger transform");
        auto [j, sign] = it->second;
        corrections[k+j*b] = sign;
    }
    return corrections;
}

mpz_class carry(const std::vector<S>& c) {
    mpz_class value;
    constexpr size_t words = (p+63)/64;
    auto out = mpz_limbs_write(value.get_mpz_t(), words);
    std::fill_n(out, words, 0);
    S carry = 0;
    for (unsigned i=0; i<n; ++i) {
        unsigned pos = start(i), width = start(i+1)-pos;
        S a = c[phase(i)] + carry;
        Limb low = Limb(a) & ((1LL<<width)-1);
        out[pos/64] |= low<<(pos%64);
        if (pos%64+width > 64) out[pos/64+1] |= low>>(64-pos%64);
        carry = a>>width;
    }
    mpz_limbs_finish(value.get_mpz_t(), words);
    require(S(long(carry))==carry, "unexpected final carry");
    value += long(carry);
    mpz_class modulus = (mpz_class(1)<<p)-1;
    if (value < 0) value += modulus;
    if (value >= modulus) value -= modulus;
    return value;
}

int main() try {
    auto d = input();
    auto c = fullSquare(d);
    auto expected = foldedSquare(d);
    auto actual = encode(c, d);
    auto repairs = decode(expected, c);
    require(!actual.empty() && repairs == actual, "incorrect decoded errors");
    for (auto [r, sign] : repairs) c[r] += sign*2*product;
    require(fold(c) == expected, "incorrect repaired checksum");
    std::printf(",\"recovered\":%zu,\"x29\":\"", repairs.size());
    printHash(carry(c));
    std::puts("\"}");
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
}
