"""Native 10M M31+M61 experiment with independent GMP endpoint checks."""

import argparse
import fcntl
from math import isfinite
from pathlib import Path
from statistics import mean, median
import tempfile
from time import monotonic

from mersenne_guarded_replay import (
    ARCHIVE, EXPONENT, build_metal, check_host, metal_source, run_worker,
)
from mersenne_native_build import PRPLL, build
from mersenne_native_middle import patch as middle
from mersenne_native_product import patch as product
from mersenne_radix_stock import INTEGER, PROBE

PLANS = {
    "10x512": "1:512:10:1K:101", "10x1024": "1:1K:10:512:101",
    "11x512": "1:512:11:1K:101", "11x1024": "1:1K:11:512:101",
    "11x512s": "1:512:11:1K:101s", "11x1024s": "1:1K:11:512:101s",
}


def tail(text):
    """Reuse the ordinary scalar row for the first T/2 groups."""
    code = Path(__file__).with_name("mersenne_native_tail.cl").read_text()
    signature = "KERNEL_CAP(G_H) tailSquareGF31("
    if text.count(signature) != 1:
        raise ValueError("expected one single-wide GF31 tail")
    begin = text.index(signature)
    body = text.index("  readTailFusedLine(in31, u, line1, me);", begin)
    special = r"""
#if PFA == 5 && MIDDLE == 10
  // Native launch has 5*T/2 groups. Each quadratic group owns four lines.
  u32 group = get_group_id(0);
  if (group >= PFA_TW/2) {
    if (group < 3*PFA_TW/2) fiveTail(lds, in31, out31, smallTrig31, group-PFA_TW/2);
    return;
  }
#endif
"""
    return text[:begin] + code + "\n" + text[begin:body] + special + text[body:]


DRIVER = r"""
struct Controls {
    Words x, y, expectedX, expectedY;
    unsigned count;
};

struct CheckedBlock {
    static void measure(const char *label, const Controls& data, unsigned trials) {
        std::string spec(label);
        bool single = spec.ends_with("s");
        if (single) spec.pop_back();
        FFTConfig plan{spec};
        const unsigned size = plan.size() >> 20;
        if ((size != 10 && size != 11) || plan.spec() != spec || !plan.isPfa() ||
            plan.shape.fft_type != FFT3161 || exponent > plan.maxExp())
            throw std::runtime_error("unexpected transform plan");
        Args args;
        args.proofResultDir = args.proofToVerifyDir = args.cacheDir = ".";
        args.setDefaults();
        if (size == 10 || single) {
            args.flags["TAIL_KERNELS"] = "0";
            args.flags["TAIL_TRIGS31"] = "0";
        }
        Context context(getDevice(args.device));
        Background background;
        TrigBufCache cache(&context);
        GpuCommon shared{&context, &args, &cache, &background};
        auto gpu = Gpu::make(exponent, shared, plan);
        std::printf("PLAN %s %llu long_carry=%d single=%d\n", label,
                    static_cast<unsigned long long>(plan.maxExp()),
                    int(gpu->useLongCarry), int(gpu->tail_single_wide));
        if (gpu->tail_single_wide != (size == 10 || single) || !gpu->tail_single_kernel)
            throw std::runtime_error("unexpected tail launch");
        const bool multiply = !data.y.empty();
        for (unsigned trial = 0; trial <= trials; ++trial) {
            gpu->writeIn(gpu->bufData, data.x);
            if (multiply) gpu->writeIn(gpu->bufCheck, data.y);
            gpu->queue.finish();
            auto start = Clock::now();
            if (multiply) gpu->modMul(gpu->bufCheck, gpu->bufData);
            auto lead = multiply ? Gpu::LEAD_MIDDLE : Gpu::LEAD_NONE;
            for (unsigned j = 1; j <= data.count; ++j) {
                auto next = gpu->useLongCarry || j == data.count ? Gpu::LEAD_NONE : Gpu::LEAD_WIDTH;
                gpu->square(gpu->bufData, gpu->bufData, lead, next);
                lead = next;
            }
            gpu->queue.finish();
            double ms = std::chrono::duration<double, std::milli>(Clock::now()-start).count();
            const Words result = gpu->readData();
            if (result != data.expectedX) {
                auto mismatch = std::mismatch(result.begin(), result.end(),
                                              data.expectedX.begin(), data.expectedX.end());
                std::fprintf(stderr, "FAIL %s trial %u first differing limb %td\n",
                             label, trial, mismatch.first - result.begin());
                throw std::runtime_error("GMP disagreement");
            }
            if (multiply && gpu->readCheck() != data.expectedY)
                throw std::runtime_error("GMP product disagreement");
            std::printf("MATCH %s %u %.6f\n", label, trial, ms/std::max(1u, data.count));
            if (trial % 2 == 0 && trial < trials)
                std::this_thread::sleep_for(std::chrono::milliseconds(300));
        }
    }
};

int run(int argc, char **argv) {
    if (argc < 6) throw std::invalid_argument("expected seed, chain length, trials, operation and plans");
    const unsigned seed = std::stoul(argv[1]);
    const unsigned count = std::stoul(argv[2]);
    const unsigned trials = std::stoul(argv[3]);
    std::string operation = argv[4];
    Controls data;
    data.count = operation == "product" ? 0 : count;
    auto start = Clock::now();
    {
        auto raw = integer::input(exponent, seed);
        data.x = stockWords(raw);
        if (operation != "square") {
            auto other = integer::input(exponent, seed ^ 0x13579bdfu);
            data.y = stockWords(other);
            data.expectedY = stockWords(integer::multiply(raw, other, exponent));
        }
        for (unsigned j = 0; j < data.count; ++j) raw = integer::square(raw, exponent);
        data.expectedX = stockWords(raw);
    }
    std::printf("REFERENCE exponent=%u seed=%u chain=%u operation=%s ms=%.2f\n",
                exponent, seed, data.count, operation.c_str(),
                std::chrono::duration<double, std::milli>(Clock::now()-start).count());
    for (int i = 5; i < argc; ++i) CheckedBlock::measure(argv[i], data, trials);
    return 0;
}
"""


def compile_probe(folder, *, stock=False):
    original, bundle = metal_source(9)
    includes = original[original.index('#include "Args.h"'):original.index("namespace {")]
    main = original[original.index("int main("):]
    common = PROBE[:PROBE.index("struct CheckedBlock")]
    driver = includes + f'#include "{INTEGER}"\n' + common + DRIVER + main
    return compile_driver(folder, driver, bundle, stock=stock)


def kernel_overrides(*, guard=False):
    cl = PRPLL / "src/cl"
    replacements = {
        "fft-middle.cl": middle((cl / "fft-middle.cl").read_text()),
        "tailsquare.cl": tail((cl / "tailsquare.cl").read_text()),
        "tailmul.cl": product((cl / "tailmul.cl").read_text()),
    }
    if guard:
        from mersenne_native_guard import kernels
        replacements.update(kernels(cl))
    return replacements


def compile_driver(folder, driver, bundle, *, stock, guard=False):
    check_host()
    if stock:
        if guard:
            raise ValueError("the checksum requires the experimental 10M build")
        return build_metal(folder, driver, bundle)
    replacements = kernel_overrides(guard=guard)
    start = monotonic()
    binary = build(folder, driver, replacements, guard=guard)
    print(f"Built {binary.name} in {monotonic()-start:.2f} s", flush=True)
    return binary


def summarize(log, plans, trials, operation, chain):
    rows = []
    for line in log.splitlines():
        if line.startswith("PLAN "):
            rows.append((line.split()[1], []))
        if line.startswith("MATCH "):
            _, plan, i, elapsed = line.split()
            if not rows or plan != rows[-1][0] or int(i) != len(rows[-1][1]):
                raise ValueError("inconsistent GMP comparison record")
            ms = float(elapsed)
            if not isfinite(ms) or ms <= 0:
                raise ValueError("nonpositive timing")
            rows[-1][1].append(ms)
    if [r[0] for r in rows] != plans or any(len(r[1]) != trials+1 for r in rows):
        raise ValueError("incomplete native run")
    costs = {}
    for plan, times in rows:
        costs.setdefault(plan, []).extend(times[1:])
    unit = {"square": "ms/square", "product": "ms/product",
            "reuse": f"ms/square including 1 product per {chain} squares"}[operation]
    for plan, times in costs.items():
        print(plan, unit, f"mean {mean(times):.4f} median {median(times):.4f}",
              f"range [{min(times):.4f}, {max(times):.4f}]", flush=True)
    return costs


def run(folder, binary, order, seed=332268407, chain=1, trials=4, operation="square"):
    if operation == "product" and chain != 1:
        raise ValueError("use reuse to combine multiplication and squaring")
    plans = [PLANS[key] for key in order]
    check_host()
    with (ARCHIVE / f"prp-{EXPONENT}/worker.lock").open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        log = run_worker([binary, str(seed), str(chain), str(trials), operation, *plans],
                         folder, limit=55)
    print(log, end="", flush=True)
    return summarize(log, plans, trials, operation, chain)


def main():
    if not __debug__:
        raise RuntimeError("pinned source checks require assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stock", action="store_true", help="link the archived unmodified 11M kernels")
    parser.add_argument("--order", choices=PLANS, nargs="+", default=["10x512", "11x1024"])
    parser.add_argument("--seed", type=int, default=332268407)
    parser.add_argument("--operation", choices=("square", "product", "reuse"), default="square")
    parser.add_argument("--chain", type=int, choices=(1, 2, 4, 8), default=1)
    parser.add_argument("--trials", type=int, choices=(2, 4, 6, 8), default=4)
    args = parser.parse_args()
    if args.stock and any(not key.startswith("11x") for key in args.order):
        parser.error("--stock requires 11M plans")
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp).resolve()
        binary = compile_probe(folder, stock=args.stock)
        run(folder, binary, args.order, args.seed, args.chain, args.trials, args.operation)


if __name__ == "__main__":
    main()
