// For one factored Mersenne PRP report, compute the short power modulo M.
// Build with the pinned checked PRPLL objects, excluding main.o.
#include "Args.h"
#include "Gpu.h"
#include "TrigBufCache.h"

#include <gmpxx.h>
#include <chrono>
#include <cstdio>
#include <iostream>

namespace {
using Clock = std::chrono::steady_clock;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

mpz_class power(const mpz_class& base, const mpz_class& exponent, const mpz_class& modulus) {
    mpz_class value;
    mpz_powm(value.get_mpz_t(), base.get_mpz_t(), exponent.get_mpz_t(), modulus.get_mpz_t());
    return value;
}
}

struct CheckedBlock {
    static Words run(Gpu& gpu, u32 p, const mpz_class& exponent) {
        const auto bits = exponent.get_str(2);
        require(bits.size() >= 5 && bits.size() <= 512, "invalid short exponent");
        // The leading four bits encode a number in [8,15], so 3^prefix fits.
        const auto prefix = stoul(bits.substr(0,4), nullptr, 2);
        u32 seed = 1;
        for (u32 i = 0; i < prefix; ++i) seed *= 3;
        gpu.writeIn(gpu.bufData, makeWords(p, seed));
        auto lead = Gpu::LEAD_NONE;
        for (size_t i = 4; i < bits.size(); ++i) {
            const auto out = gpu.useLongCarry || i+1 == bits.size() ? Gpu::LEAD_NONE : Gpu::LEAD_WIDTH;
            gpu.square(gpu.bufData, gpu.bufData, lead, out, bits[i] == '1');
            lead = out;
            if ((i-3) % 8 == 0) gpu.queue.finish();
        }
        return gpu.readData();
    }

    // Keep V_n and V_(n+1) in the two registers. Doubling uses the
    // Lucas-Lehmer square. The odd term is V_n V_(n+1) - V_1.
    static Words trace(Gpu& gpu, u32 p, const mpz_class& exponent) {
        gpu.writeIn(gpu.bufData, makeWords(p,4));
        gpu.writeIn(gpu.bufCheck, makeWords(p,14));
        const auto bits = exponent.get_str(2);
        for (size_t i = 1; i < bits.size(); ++i) {
            auto& even = bits[i] == '0' ? gpu.bufData : gpu.bufCheck;
            auto& odd = bits[i] == '0' ? gpu.bufCheck : gpu.bufData;
            gpu.modMul(odd, even);
            // The Metal plan uses signed 64-bit digits. The first digit
            // remains in the centered interval after subtracting four.
            Word first;
            odd.read(&first, 1);
            require(first >= -(Word(1) << 35)+4 && first < (Word(1) << 35),
                    "first digit outside trace range");
            odd.write({first-4});
            gpu.square(even, even, Gpu::LEAD_NONE, Gpu::LEAD_NONE, false, true);
        }
        return gpu.readData();
    }
};

mpz_class smallTrace(const mpz_class& exponent, const mpz_class& modulus) {
    // Independent powering in Z[sqrt(3)]/modulus.
    mpz_class a = 1, b = 0;
    for (char bit : exponent.get_str(2)) {
        const mpz_class x = (a*a + 3*b*b) % modulus;
        const mpz_class y = 2*a*b % modulus;
        if (bit == '1') {
            a = (2*x + 3*y) % modulus;
            b = (x + 2*y) % modulus;
        } else {
            a = x;
            b = y;
        }
    }
    return 2*a % modulus;
}

int main(int argc, char** argv) try {
    const auto start = Clock::now();
    const bool trace = argc == 5 && string(argv[4]) == "trace";
    require(argc == 4 || trace, "usage: cofactor-power p f short-exponent [trace]");
    const auto p = stoul(argv[1]);
    const mpz_class f(argv[2],10), e(argv[3],10);
    require(p >= 332192807 && p <= 510000000 && p%2 && f > 3, "invalid Mersenne cofactor input");
    if (trace) {
        require(p < 335544320 && f%24 == 7 && 4*e == f+1, "unsupported LL input");
    } else {
        require(e == f-1 || 2*e == f+1, "bad short exponent");
    }
    require(power(2, p, f) == 1, "bad divisor");
    Args args;
    args.proofResultDir = args.proofToVerifyDir = args.cacheDir = ".";
    args.setDefaults();
    Context context(getDevice(args.device));
    Background background;
    TrigBufCache cache(&context);
    GpuCommon shared{&context, &args, &cache, &background};
    const FFTConfig plan{p < 360000000 ? "1:512:9:1K:101" : "1:512:14:1K:101"};
    require(plan.maxExp() >= p, "short transform");
    auto gpu = Gpu::make(p, shared, plan);
    const auto words = trace ? CheckedBlock::trace(*gpu,p,e) : CheckedBlock::run(*gpu,p,e);
    require(words.size() == nWords(p), "incomplete register");
    mpz_class value;
    mpz_import(value.get_mpz_t(), words.size(), -1, sizeof(u32), 0, 0, words.data());
    const mpz_class modulus = (mpz_class(1) << p) - 1;
    require(value > 0 && value < modulus, "noncanonical power");
    const mpz_class check = value % f;
    require(check == (trace ? smallTrace(e,f) : power(3,e,f)), "independent small-modulus check failed");
    // value = h*C + y.  Since C = -1/f (mod 2^64), h and the low limb
    // of value suffice to recover the low limb of y = value mod C.
    const mpz_class c = modulus/f;
    const mpz_class h = value/c;
    require(value != h*c, "zero modulo cofactor");
    const double seconds = std::chrono::duration<double>(Clock::now() - start).count();
    static_assert(sizeof(unsigned long) == 8);
    printf("CHECK %lu %s %s %016lx %s %s %.5f\n", p, f.get_str().c_str(),
           e.get_str().c_str(), value.get_ui(), h.get_str().c_str(), check.get_str().c_str(), seconds);
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
} catch (const string& e) {
    std::cerr << e << '\n';
    return 1;
} catch (const char* e) {
    std::cerr << e << '\n';
    return 1;
}
