// Full-size positive and negative control. Link the checked PRPLL build
// without main.o or Stage2.o. No work queue, checkpoint or GCD on M_p.
#include "TrigBufCache.h"
#include "Stage2.cpp"
#include <gmpxx.h>
#include <cstdio>

namespace {
constexpr u32 p = 335079413;
constexpr u64 r = 3319117, d = 30, scale = 1001, target = 111071;
constexpr u64 exponent = 4476547499790758200ULL;
const mpz_class q("14858184907863001984509401");
static_assert(target*d - 13*scale == r);

void require(bool good, const char* error) {
    if (!good) throw runtime_error(error);
}

mpz_class powerMod(const mpz_class& base, u64 e) {
    mpz_class result;
    mpz_powm_ui(result.get_mpz_t(), base.get_mpz_t(), e, q.get_mpz_t());
    return result;
}

void verify(const Words& w, const mpz_class& residue, const char* name) {
    mpz_class actual;
    mpz_import(actual.get_mpz_t(), w.size(), -1, sizeof(u32), 0, 0, w.data());
    require(w.size() == nWords(p) && actual > 0 && actual < (mpz_class(1) << p)-1,
            "invalid full-size register");
    require(actual % q == residue, name);
    printf("PASS %s mod q %s\n", name, residue.get_str().c_str());
}
}

struct CheckedBlock {
    static Words raise(Gpu& gpu, const Words& words, u64 e) {
        gpu.writeIn(gpu.bufData, words);
        gpu.exponentiate(gpu.bufData, e);
        return gpu.readData();
    }
};

int main() try {
    setvbuf(stdout, nullptr, _IONBF, 0);
    const mpz_class xq = powerMod(3, exponent);
    require(powerMod(2, p) == 1 && q-1 == mpz_class(static_cast<unsigned long>(exponent))*static_cast<u32>(r)
            && xq != 1 && powerMod(xq, r) == 1, "invalid historical seed");
    Args args;
    args.proofResultDir = args.proofToVerifyDir = args.cacheDir = ".";
    args.setDefaults();
    Context context(getDevice(args.device));
    Background background;
    TrigBufCache cache(&context);
    GpuCommon shared{&context, &args, &cache, &background};
    const FFTConfig fft{"1:512:9:1K:101"};
    require(fft.maxExp() >= p && Stage2::supports(fft), "incompatible transform");
    auto gpu = Gpu::make(p, shared, fft);
    auto x = CheckedBlock::raise(*gpu, makeWords(p, 3), exponent);
    verify(x, xq, "base");
    auto base = CheckedBlock::raise(*gpu, x, scale*scale);
    verify(base, powerMod(xq, scale*scale), "scaled base");
    pm1::Stage2Plan plan;
    plan.D = d;
    plan.M = 15;
    plan.ns = {1, 7, 11, 13};
    Stage2Run run(*gpu, plan, base);
    require(run.memoryTest() == plan.nTable(), "table memory check failed");
    require(run.buildTable() == plan.nTable(), "scaled table check failed");
    // Stage2Run keeps a reference to base. Use x for centers and y for
    // the table. Cross-check the scaled powers with GMP modulo q.
    base.swap(x);
    x.clear();
    x.shrink_to_fit();
    run.setAcc(makeWords(p, 1));
    constexpr u64 first = target - 25;
    run.startK(first);
    mpz_class expected = 1;
    auto apply = [&](u64 k, const vector<u32>& indices) {
        run.blockOn(indices);
        const auto giant = powerMod(xq, k*d*k*d);
        for (u32 index : indices) {
            const u64 offset = plan.ns.at(index)*scale;
            expected *= giant - powerMod(xq, offset*offset);
            mpz_mod(expected.get_mpz_t(), expected.get_mpz_t(), q.get_mpz_t());
        }
    };
    // Warm up once, then time six groups of 4 centers. Include 2 products
    // for each giant step. Each independent block starts and ends in words.
    for (u64 k = first; k < target; ++k) {
        apply(k, {0,1,2,3});
        run.stepK();
        if ((target - k - 1) % 4 == 0) {
            run.finish();
            static Timer timer;
            const double seconds = timer.reset();
            if (k > first) printf("SAMPLE 24 %.6f ms/product\n", seconds*1000/24);
        }
    }
    require(run.aOK(target), "giant recurrence mismatch");
    apply(target, {0,1,2});
    require(expected != 0, "unexpected early hit");
    verify(run.getAcc(), expected, "negative control");
    apply(target, {3});
    require(expected == 0, "expected order missing");
    verify(run.getAcc(), expected, "positive control");
    require(run.tableOK() && run.roeCheck(), "table or roundoff failure");
    printf("PASS M%u q=%s r=%llu g=%llu k=%llu n=13\n", p, q.get_str().c_str(), r, scale, target);
    return 0;
} catch (const std::exception& error) {
    fprintf(stderr, "%s\n", error.what());
    return 1;
} catch (const string& error) {
    fprintf(stderr, "%s\n", error.c_str());
    return 1;
} catch (const char* error) {
    fprintf(stderr, "%s\n", error);
    return 1;
}
