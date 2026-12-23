// The benchmark builds twice, with the stock and the parity-assisted CheckedBlock.
#include "checked.inc"

int run(int argc, char** argv) {
    if (argc != 4) throw std::invalid_argument("expected directory, plan and mode");
    const std::string mode = argv[3];
    Args args;
    args.proofResultDir = args.proofToVerifyDir = args.cacheDir = ".";
    args.setDefaults();
    if (mode != "baseline") args.flags["L1CUDA"] = "3";
    const FFTConfig plan{argv[2]};
#ifdef PARITY_WORKER
    // Each alternating square has different parity buffers. A cached
    // single-square CUDA graph would repeatedly use the first pair.
    args.flags["GRAPHS"] = "0";
    if (mode != "parity" || plan.shape.size() != (1u << 23) ||
        plan.maxExp() + (1u << 22) < exponent)
        throw std::invalid_argument("unsupported parity plan");
#else
    if ((mode != "baseline" && mode != "pipeline") || plan.maxExp() < exponent)
        throw std::invalid_argument("unsupported standard plan");
#endif
    Context context(getDevice(args.device));
    Background background;
    TrigBufCache cache(&context);
    GpuCommon shared{&context, &args, &cache, &background};
    auto gpu = Gpu::make(exponent, shared, plan);
    CheckedBlock worker{*gpu, argv[1], false};
#ifndef PARITY_WORKER
    worker.pipeline = mode == "pipeline";
#endif
    // Compile all paths, including the final Gerbicz check, on a short
    // interval with an independent CPU endpoint. Restore before timing.
    worker.restore(origin);
    worker.segment(origin, origin + 2 * block, false);
    worker.restore(origin);
    for (unsigned start : {origin, origin + interval}) {
        const auto begin = Clock::now();
        worker.segment(start, start + interval, false);
        const auto elapsed = std::chrono::duration<double>(Clock::now() - begin);
        std::printf("SECONDS %u %.9f\n", start + interval, elapsed.count());
    }
    return 0;
}
