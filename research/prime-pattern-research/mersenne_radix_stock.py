"""Time isolated 11M stock PRPLL Metal squares against the matched GMP reference."""

import argparse
import fcntl
from math import isfinite
from pathlib import Path
from statistics import mean, median
import tempfile

from mersenne_guarded_replay import (
    ARCHIVE, EXPONENT, build_metal, check_host, metal_source, run_worker,
)

INTEGER = Path(__file__).resolve().with_name("mersenne_radix_integer.hpp")
PLANS = {512: "1:512:11:1K:101", 1024: "1:1K:11:512:101"}
TRIALS = 8

PROBE = r"""
#include <cstring>

namespace {
constexpr unsigned exponent = 409909919;
using Clock = std::chrono::steady_clock;

// PRPLL's Words has 32-bit limbs. The final high half of a padded 64-bit
// reference limb is omitted when the exponent ends in the lower half.
Words stockWords(const integer::Words& value) {
    static_assert(std::endian::native == std::endian::little);
    Words result((exponent + 31) / 32);
    std::memcpy(result.data(), value.data(), result.size() * sizeof(u32));
    return result;
}
} // namespace

struct CheckedBlock {
    static int run(int argc, char** argv);
};

int CheckedBlock::run(int argc, char** argv) {
    if (argc != 4) throw std::invalid_argument("expected plan, seed and trial count");
    const FFTConfig plan{argv[1]};
    const unsigned seed = std::stoul(argv[2]);
    const unsigned trials = std::stoul(argv[3]);
    if (plan.spec() != argv[1] || plan.size() != (11u << 20) || exponent > plan.maxExp())
        throw std::runtime_error("invalid stock plan for this exponent");
    Words x, expected;
    {
        const auto input = integer::input(exponent, seed);
        x = stockWords(input);
        expected = stockWords(integer::square(input, exponent));
    }
    Args args;
    args.proofResultDir = args.proofToVerifyDir = args.cacheDir = ".";
    args.setDefaults();
    Context context(getDevice(args.device));
    Background background;
    TrigBufCache cache(&context);
    GpuCommon shared{&context, &args, &cache, &background};
    auto gpu = Gpu::make(exponent, shared, plan);
    std::printf("STOCK exponent=%u seed=%u max_exp=%llu\n", exponent, seed,
                static_cast<unsigned long long>(plan.maxExp()));
    for (unsigned i = 0; i <= trials; ++i) {
        gpu->writeIn(gpu->bufData, x);
        gpu->queue.finish();
        const auto start = Clock::now();
        // The single-buffer overload uses LEAD_NONE at both boundaries.
        gpu->square(gpu->bufData);
        gpu->queue.finish();
        const double ms = std::chrono::duration<double, std::milli>(Clock::now() - start).count();
        if (gpu->readData() != expected)
            throw std::runtime_error("GMP square mismatch at trial " + std::to_string(i));
        std::printf("MATCH %u %.6f\n", i, ms);
        // Trial zero warms up the plan. Rest before each timed pair.
        if (i % 2 == 0 && i < trials)
            std::this_thread::sleep_for(std::chrono::milliseconds(300));
    }
    return 0;
}

int run(int argc, char** argv) {
    return CheckedBlock::run(argc, argv);
}
"""


def build(folder):
    driver, bundle = metal_source(9)
    includes = driver[driver.index('#include "Args.h"'):driver.index("namespace {")]
    main = driver[driver.index("int main("):]
    code = includes + f'#include "{INTEGER}"\n' + PROBE + main
    return build_metal(folder, code, bundle)


def summarize(log, plan, seed):
    if f"FFT: 11M {plan} " not in log or f"STOCK exponent=409909919 seed={seed} " not in log:
        raise RuntimeError("Unexpected stock configuration")
    values = []
    for line in log.splitlines():
        if line.startswith("MATCH "):
            _, trial, elapsed = line.split()
            ms = float(elapsed)
            if int(trial) != len(values) or not isfinite(ms) or ms <= 0:
                raise RuntimeError("Invalid stock timing record")
            values.append(ms)
    if len(values) != TRIALS + 1:
        raise RuntimeError("Missing verified stock squares")
    timed = values[1:]
    pairs = [mean(timed[j:j+2]) for j in range(0, TRIALS, 2)]
    print("Stock synchronized wall ms per square",
          f"mean {mean(timed):.3f} median {median(timed):.3f}",
          "pair means", *(round(ms, 3) for ms in pairs))


def main():
    if not __debug__:
        raise RuntimeError("Pinned source checks require assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--width", type=int, choices=PLANS, default=512)
    parser.add_argument("--seed", type=int, choices=(332268407, 409909919), default=332268407)
    args = parser.parse_args()
    plan = PLANS[args.width]
    with (ARCHIVE / f"prp-{EXPONENT}/worker.lock").open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        check_host()
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp).resolve()
            binary = build(folder)
            check_host()
            log = run_worker([binary, plan, str(args.seed), str(TRIALS)], folder, limit=55)
    print(log, end="")
    summarize(log, plan, args.seed)


if __name__ == "__main__":
    main()
