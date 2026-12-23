// Run PRPLL's native P-1 stages on one new input, from 3 in a fresh directory.
#include "registers.inc"
#include "Task.h"
#include "Gcd.h"
#include "Pm1.h"
#include "Stage2.h"

void snapshot(u64 bits, Words value) {
    validate(value);
    saveValue("prefix-" + std::to_string(bits) + ".bin", value);
}

void recordPlan(const pm1::Stage2Plan& plan) {
    std::ofstream out("items.txt");
    out << plan.D << ' ' << plan.M << ' ' << plan.nTable() << ' '
        << plan.kBegin << ' ' << plan.kEnd << ' ' << plan.nPairs << '\n';
    pm1::Stage2Window window;
    for (u64 w = 0; w < plan.nWindows(); ++w) {
        pm1::planWindow(plan, w, window);
        for (u64 k = window.kLo; k < window.kHi; ++k) {
            for (u32 j = 0; j < window.count(k); ++j) {
                out << k << ' ' << plan.ns.at(window.items(k)[j]) << '\n';
            }
        }
    }
    out.close();
    if (!out) throw std::runtime_error("cannot export stage-two plan");
}

int run(int argc, char** argv) {
    Task task{};
    task.kind = Task::PM1;
    task.exponent = exponent;
    task.B1 = 15000;
    task.B2 = 180000;
    auto power = pm1::stage1Exponent(exponent, task.B1);
    if (pm1::bitLength(power) != 21657) throw std::runtime_error("incorrect bit count");
    std::ofstream out("exponent.le", std::ios::binary);
    out.write(reinterpret_cast<const char*>(power.data()), power.size() * sizeof(u32));
    out.close();
    if (!out) throw std::runtime_error("cannot export exponent");

    Args args;
    args.proofResultDir = args.proofToVerifyDir = args.cacheDir = ".";
    args.setDefaults();
    Context context(getDevice(args.device));
    Background background;
    TrigBufCache cache(&context);
    GpuCommon shared{&context, &args, &cache, &background};
    const FFTConfig plan{"1:512:9:1K:101"};
    if (plan.maxExp() < exponent || !Stage2::supports(plan))
        throw std::runtime_error("unsupported transform");
    auto gpu = Gpu::make(exponent, shared, plan);
    if (argc == 2 && std::string_view(argv[1]) == "--control") {
        auto test = Stage2::run(*gpu, task.B1, 15077, makeWords(exponent, 2), 30, 15);
        if (test.status != Stage2Result::DONE || test.nErrors || test.nMul != 15)
            throw std::runtime_error("control failed " + test.why);
        validate(test.acc);
        saveValue("control.bin", test.acc);
        return 0;
    }
    if (argc != 1) throw std::invalid_argument("expected no arguments");
    Gcd gcd(shared);
    auto start = Clock::now();
    auto first = gpu->pm1Stage1(task, gcd);
    const auto middle = Clock::now();
    validate(first.x);
    if (first.nErrors || first.nJacobi || pm1::isOne(first.x))
        throw std::runtime_error("invalid stage one");
    auto copy = first.x;
    saveValue("x.bin", copy);
    std::printf("CHECKED ONE %.6f\n", std::chrono::duration<double>(middle - start).count());
    auto second = Stage2::run(*gpu, task.B1, task.B2, first.x);
    const auto end = Clock::now();
    if (second.status != Stage2Result::DONE || second.nErrors || !second.nMul)
        throw std::runtime_error("invalid stage two " + second.why);
    validate(second.acc);
    saveValue("acc.bin", second.acc);
    std::printf("CHECKED TWO %.6f %llu\n", std::chrono::duration<double>(end - middle).count(),
                static_cast<unsigned long long>(second.nMul));
    return 0;
}

#include "main.inc"
