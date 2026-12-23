// First full-size Phi_10 reduction. Compare ordinary division with signed
// folding at X^5 = -1 and X^4 = X^3-X^2+X-1.
#include <gmpxx.h>
#include <openssl/sha.h>
#include <array>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
constexpr unsigned long m = 1UL << 20;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

size_t bits(const mpz_class& x) {
    return mpz_sizeinbase(x.get_mpz_t(),2);
}

void report(const mpz_class& x, unsigned step, size_t width) {
    std::vector<unsigned char> raw(width,0);
    const size_t bytes = (bits(x)+7)/8;
    require(x>0 && bytes<=width,"residue width");
    size_t count;
    mpz_export(raw.data()+width-bytes,&count,1,1,1,0,x.get_mpz_t());
    unsigned char digest[SHA256_DIGEST_LENGTH];
    require(count==bytes && SHA256(raw.data(),width,digest),"export or hash failure");
    std::printf("%u %zu %016lx ",step,bits(x),x.get_ui());
    for (auto byte : digest) std::printf("%02x",byte);
    std::puts("");
}

mpz_class fold(mpz_class input, const mpz_class& odd, unsigned long shift,
               const mpz_class& modulus) {
    // Each division by X uses the odd part only above the shift.
    std::array<mpz_class,5> coefficients;
    for (unsigned i=0; input>0; ++i) {
        require(i<10,"unexpected quotient length");
        mpz_class upper = input >> shift;
        mpz_class digit, remainder;
        mpz_fdiv_r_2exp(digit.get_mpz_t(),input.get_mpz_t(),shift);
        mpz_tdiv_qr(input.get_mpz_t(),remainder.get_mpz_t(),upper.get_mpz_t(),odd.get_mpz_t());
        digit += remainder << shift;
        if (i<5) coefficients[i] += digit;
        else coefficients[i-5] -= digit;
    }
    mpz_class value = 0;
    for (int i=3; i>=0; --i) {
        value *= odd;
        value <<= shift;
        value += coefficients[i];
        if (i%2) value += coefficients[4];
        else value -= coefficients[4];
    }
    require(value>-4*modulus && value<4*modulus,"fold bound");
    while (value<0) value += modulus;
    while (value>=modulus) value -= modulus;
    return value;
}
}

int main() try {
    mpz_class base, expected, odd, x;
    unsigned long a,d,w,step,prefix;
    size_t modulus_bits,squares,plain,before_bits,raw_bits;
    require(bool(std::cin>>base>>a>>d>>w>>step>>prefix>>modulus_bits>>squares
                         >>plain>>before_bits>>raw_bits>>std::hex>>expected),"missing schedule");
    require(base==(mpz_class(d)<<a) && a*m==plain+1 && step<32,"input mismatch");
    mpz_ui_pow_ui(odd.get_mpz_t(),d,m);
    x = odd << (a*m);
    const mpz_class square = x*x;
    const mpz_class modulus = square*square-x*square+square-x+1;
    const mpz_class exponent = (modulus-1)/(2*d);
    require(bits(modulus)==modulus_bits && bits(exponent)==squares+1 &&
            exponent*(2*d)==modulus-1 && mpz_scan1(exponent.get_mpz_t(),0)==plain &&
            (exponent>>(squares+1-1024))==expected &&
            (exponent>>(squares-step))==prefix,"incorrect prefix or bit lengths");
    const size_t width = (bits(modulus)+7)/8;
    mpz_class seed;
    mpz_ui_pow_ui(seed.get_mpz_t(),w,prefix>>1);
    require(bits(seed)==before_bits && seed<modulus,"unexpected earlier wrap");
    report(seed,step-1,width);
    mpz_class raw = seed*seed;
    if (prefix&1) raw *= w;
    require(bits(raw)==raw_bits && raw>=modulus,"wrong first reduction");
    const mpz_class reference = raw%modulus;
    raw = 0;
    mpz_ui_pow_ui(raw.get_mpz_t(),w,prefix);
    const mpz_class result = fold(std::move(raw),odd,a*m,modulus);
    require(result==reference,"independent reduction mismatch");
    report(result,step,width);
    return 0;
} catch (const std::exception& error) {
    std::cerr<<error.what()<<'\n';
    return 1;
}
