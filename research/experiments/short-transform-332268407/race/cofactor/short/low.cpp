// PRPLL Metal, using the same pinned objects as cofactor_power.cpp.
// Read only the word needed by the quotient-free archive comparison.
#include "Args.h"
#include "Gpu.h"
#include "TrigBufCache.h"
#include "state.h"
#include <gmpxx.h>
#include <chrono>
#include <cstdio>
#include <iostream>
#include <optional>

namespace {
using Timer=std::chrono::steady_clock;

void check(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}

double seconds(Timer::time_point begin) {
    return std::chrono::duration<double>(Timer::now()-begin).count();
}

// The incoming carry is bounded even for unnormalized signed 64-bit
// words. With digit widths 25..40 its absolute value is at most
// (2^63+2^40)/(2^25-1) < 2^40, by taking the largest carry in the cycle.
// The two extreme inputs bracket the exact result by monotonicity.
std::optional<u64> fromWindow(const vector<Word>& words,u32 n,u32 p) {
    check(n>=128 && words.size()==128 && p/n>=25 && (p+n-1)/n<=40,"invalid read window");
    constexpr i128 limit=i128(1)<<40;
    i128 lo=-limit,hi=limit;
    for (u32 j=0;j<32;++j) {
        u32 bits=bitlen(n,p,n-32+j);
        lo=(lo+words[j])>>bits;
        hi=(hi+words[j])>>bits;
    }
    if (lo!=hi) return std::nullopt;
    u64 low=0;
    for (u32 j=0,used=0;used<64;++j) {
        u32 bits=bitlen(n,p,j);
        i128 value=words[32+j]+lo;
        low|=(u64(value)&((u64(1)<<bits)-1))<<used;
        lo=value>>bits;
        used+=bits;
    }
    return low;
}
}  // namespace

struct CheckedBlock {
    static void power(Gpu& gpu,u32 p,const string& binary,u32 prefix) {
        const u32 initial=stoul(binary.substr(0,prefix),nullptr,2);
        check(prefix<=24 && prefix<binary.size() && 2*initial<p,"invalid prefix");
        // A short exact power on the CPU skips the sparse leading squares.
        mpz_class seed;
        mpz_ui_pow_ui(seed.get_mpz_t(),3,initial);
        Words input(nWords(p),0);
        size_t written=0;
        mpz_export(input.data(),&written,-1,sizeof(u32),0,0,seed.get_mpz_t());
        check(written<=input.size(),"seed too large");
        gpu.writeIn(gpu.bufData,input);
        auto lead=Gpu::LEAD_NONE;
        for (u32 i=prefix;i<binary.size();++i) {
            const auto out=gpu.useLongCarry || i+1==binary.size() ? Gpu::LEAD_NONE : Gpu::LEAD_WIDTH;
            gpu.square(gpu.bufData,gpu.bufData,lead,out,binary[i]=='1');
            lead=out;
            if ((i-prefix+1)%8==0) gpu.queue.finish();
        }
        gpu.queue.finish();
    }

    static std::optional<u64> low(Gpu& gpu) {
        gpu.readResidue(gpu.bufSmallOut,gpu.bufData);
        return fromWindow(gpu.readWords(gpu.bufSmallOut),gpu.N,gpu.E);
    }
};

int main(int argc,char** argv) try {
    check(argc==7,"usage: low p exponent prefix fft verify fold");
    const u32 p=stoul(argv[1]),prefix=stoul(argv[3]);
    const mpz_class exponent(argv[2],10);
    const bool verify=stoul(argv[5])!=0;
    const u32 fold=stoul(argv[6]);
    check(p>=332192807 && p<=1000000007 && p%2 && exponent>0 && prefix>=4 && prefix<=24,
          "invalid input");
    check(!fold || (verify && fold>=332192807 && p==3*fold),"invalid fold");
    const string binary=exponent.get_str(2);
    check(binary.size()>prefix && binary.size()<=512,"bad exponent");
    const auto begin=Timer::now();
    Args args;
    args.proofResultDir=args.proofToVerifyDir=".";
    args.setDefaults();
    Context context(getDevice(args.device));
    Background background;
    TrigBufCache cache(&context);
    GpuCommon shared{&context,&args,&cache,&background};
    FFTConfig plan{string(argv[4])};
    check(plan.maxExp()>=p,"short transform");
    auto gpu=Gpu::make(p,shared,plan);
    const auto start=Timer::now();
    CheckedBlock::power(*gpu,p,binary,prefix);
    double elapsed=seconds(start);
    auto reading=Timer::now();
    auto word=CheckedBlock::low(*gpu);
    double small=seconds(reading);
    u64 folded=0;
    double whole=0;
    const bool resolved=word.has_value();
    if (verify || !resolved) {
        reading=Timer::now();
        Words value=gpu->readData();
        check(value.size()==nWords(p),"invalid output length");
        u64 full=residue(value);
        if (resolved) check(full==*word,"low read mismatch");
        word=full;
        whole=seconds(reading);
        if (fold) {
            mpz_class raw;
            mpz_import(raw.get_mpz_t(),value.size(),-1,sizeof(u32),0,0,value.data());
            mpz_class mask=(mpz_class(1)<<fold)-1;
            // 2^(3*fold)-1 is a multiple of 2^fold-1.
            mpz_class sum=(raw&mask)+((raw>>fold)&mask)+(raw>>(2*fold));
            sum%=mask;
            folded=sum.get_ui();
        }
    }
    std::printf("LOW %u %zu %u %016llX %d %016llX %.8f %.8f %.8f %.8f\n",
                p,binary.size()-prefix,prefix,(unsigned long long)*word,int(resolved),
                (unsigned long long)folded,elapsed,small,whole,seconds(begin));
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<std::endl;
    return 1;
} catch (const string& e) {
    std::cerr<<e<<std::endl;
    return 1;
} catch (const char* e) {
    std::cerr<<e<<std::endl;
    return 1;
}
