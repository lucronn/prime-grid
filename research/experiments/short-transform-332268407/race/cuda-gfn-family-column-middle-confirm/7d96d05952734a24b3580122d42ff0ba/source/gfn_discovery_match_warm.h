// Host check of the d=484 state after the first 28 exponent steps.
#pragma once

#include <cstdint>

#if defined(__CUDA_ARCH__)
namespace match_warm {
void check(const std::uint32_t*, const std::uint8_t*);
}
#else

#include "gfn_discovery_parity_restart.h"
#include <algorithm>
#include <string>
#if defined(__APPLE__)
#include <CommonCrypto/CommonDigest.h>
#else
#include <dlfcn.h>
#endif

namespace match_warm {
namespace detail {
using namespace parity_restart::detail;
constexpr std::size_t width = 20;

inline std::string digest(const std::uint8_t* bytes, std::size_t size) {
    unsigned char out[32];
#if defined(__APPLE__)
    require(CC_SHA256(bytes, CC_LONG(size), out)==out, "warm SHA256");
#else
    void* library = nullptr;
    for (const char* name : {"libcrypto.so.3", "libcrypto.so.1.1", "libcrypto.so"}) {
        library = dlopen(name, RTLD_NOW | RTLD_LOCAL);
        if (library) break;
    }
    require(library!=nullptr, "warm libcrypto unavailable");
    using Hash = unsigned char* (*)(const unsigned char*, std::size_t, unsigned char*);
    const auto sha = reinterpret_cast<Hash>(dlsym(library,"SHA256"));
    const bool ok = sha && sha(bytes,size,out)==out;
    dlclose(library);
    require(ok, "warm SHA256");
#endif
    constexpr char hex[] = "0123456789abcdef";
    std::string result;
    for (unsigned char byte : out) {
        result += hex[byte >> 4];
        result += hex[byte & 15];
    }
    return result;
}

inline void pack(Big& digit, Big& carry, const Big& base, std::uint8_t* bytes) {
    digit += carry;
    mpz_fdiv_qr(carry.get_mpz_t(),digit.get_mpz_t(),digit.get_mpz_t(),base.get_mpz_t());
    std::fill_n(bytes,width,0);
    mpz_export(bytes,nullptr,-1,1,0,0,digit.get_mpz_t());
}

inline Bits canonical(const std::uint32_t* words, const std::uint8_t* parity, std::size_t n) {
    require(words && parity && n && n<=length && n%2==0, "warm image shape");
    const auto a = reinterpret_cast<std::uintptr_t>(words);
    const auto b = reinterpret_cast<std::uintptr_t>(parity);
    require(a<b ? b-a>=11*n*sizeof(*words) : a-b>=n, "warm image overlap");
    const Plan plan;
    require(mpz_sizeinbase(plan.base.get_mpz_t(),2)<=8*width, "warm digit size");
    const std::size_t strip = std::min(n,std::size_t(4096));
    Image image(11*strip);
    Bits bits(strip), bytes(n*width);
    Big carry = 0;
    for (std::size_t start=0; start<n; start+=strip) {
        const auto count = std::min(strip,n-start);
        for (std::size_t j=0; j<11; ++j)
            std::copy_n(words+j*n+start,count,image.data()+j*strip);
        std::copy_n(parity+start,count,bits.data());
        for (std::size_t i=0; i<count; ++i) {
            // Recover e_i itself. The restart's optional export input is zero.
            auto row = plan.read(image,bits,i,0);
            pack(row.digit,carry,plan.base,bytes.data()+width*(start+i));
        }
    }
    // Signed digits in [-C,C] leave a terminal carry in [-2,1]. Subtract
    // it at the head since C^n=-1. A second wrap handles -C^n-1 -> 0.
    // The only remaining cycle represents -1, outside the recorded range.
    Big digit;
    for (int pass=0; pass<2 && carry!=0; ++pass) {
        carry = -carry;
        for (std::size_t i=0; i<n && carry!=0; ++i) {
            auto* dest = bytes.data()+i*width;
            mpz_import(digit.get_mpz_t(),width,-1,1,0,0,dest);
            pack(digit,carry,plan.base,dest);
        }
    }
    require(carry==0, "warm exceptional residue");
    return bytes;
}

inline void verify(const std::uint32_t* words, const std::uint8_t* parity, std::size_t n,
                   const char* low, const char* high) {
    const auto bytes = canonical(words,parity,n);
    const auto size = bytes.size()/2;
    require(digest(bytes.data(),size)==low, "warm low digits");
    require(digest(bytes.data()+size,size)==high, "warm high digits");
}
} // namespace detail

inline void check(const std::uint32_t* words, const std::uint8_t* parity) {
    // gfn_discovery_plane_witness.py, E=0x15e064a8, little-endian digits of
    // 3^E / 484 modulo C^n+1. Each half covers 1,048,576 ordinary digits.
    detail::verify(words,parity,parity_restart::detail::length,
        "82ee0295cdffa7fe594af4b84f2568a8e0866b1f317cd454f239d9c049b3adcb",
        "97bbb48fe00797e31d2410d99eba41d22222766a746f02330086053d6624b480");
}
} // namespace match_warm

#endif
