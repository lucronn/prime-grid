// Compiled once for both exponents. checked.inc supplies the project's
// checked segment, with the phase and register dimensions derived from p.
#include "includes.inc"

namespace leader {
constexpr unsigned exponent = 337223773;
#include "checked.inc"
#include "seed.inc"
}
namespace original {
constexpr unsigned exponent = 332268407;
#include "checked.inc"
#include "seed.inc"
}

int run(int argc, char** argv) {
    if (argc != 3) throw std::invalid_argument("expected exponent and plan");
    const unsigned p = leader::number(argv[1]);
    const FFTConfig plan{argv[2]};
    if (plan.maxExp() < p || p < plan.minBpw() * plan.size())
        throw std::runtime_error("unsupported transform length");
    std::printf("PLAN %u %s %llu\n", p, argv[2], (unsigned long long)plan.maxExp());

    Args args;
    args.proofResultDir = args.proofToVerifyDir = args.cacheDir = ".";
    args.setDefaults();
    if (plan.FFT_FP32) {
        args.flags["TABMUL_CHAIN32"] = "1";
        args.flags["TAIL_TRIGS32"] = "0";
    }
    Context context(getDevice(args.device));
    Background background;
    TrigBufCache cache(&context);
    GpuCommon shared{&context, &args, &cache, &background};
    auto gpu = Gpu::make(p, shared, plan);
    if (p == leader::exponent) leader::timePlan(*gpu);
    else if (p == original::exponent) original::timePlan(*gpu);
    else throw std::invalid_argument("unexpected exponent");
    return 0;
}

#include "main.inc"
