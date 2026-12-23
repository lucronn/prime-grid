"""Compare two resident base-3 Gerbicz intervals on native and original PRPLL builds."""

import argparse
import fcntl
from math import isfinite
from pathlib import Path
from shutil import copyfile
from statistics import mean
import tempfile
from time import monotonic

from mersenne_guarded_replay import ARCHIVE, EXPONENT, check_host, metal_source, run_worker
from mersenne_native_probe import PLANS, compile_driver

# Last archived candidate below 39 bits/word. 5 mod 8 permits a small exact seed.
CANDIDATE = 408_944_629
INTERVAL = 64
ENDPOINTS = (69, 133)

CONSTANTS = """
constexpr unsigned exponent = %d;
constexpr unsigned block = 8, phase = exponent %% block, interval = %d;
constexpr size_t wordCount = (exponent + 31) / 32, bytes = (exponent + 7) / 8;
using Clock = std::chrono::steady_clock;
static_assert(std::endian::native == std::endian::little && phase == 5);
""" % (CANDIDATE, INTERVAL)


DRIVER = r"""
// For the seed and first eight steps all powers fit without reduction.
Words power3(unsigned power) {
    mpz_class x;
    mpz_ui_pow_ui(x.get_mpz_t(), 3, power);
    Words words(wordCount);
    if (mpz_sizeinbase(x.get_mpz_t(), 2) >= exponent)
        throw std::runtime_error("unreduced reference too large");
    mpz_export(words.data(), nullptr, -1, sizeof(u32), 0, 0, x.get_mpz_t());
    return words;
}

double ms(Clock::duration elapsed) {
    return std::chrono::duration<double, std::milli>(elapsed).count();
}

struct CheckedBlock {
    Gpu& gpu;
    bool compare;
    static constexpr unsigned longBlock = 64, longInterval = 2048;
    static constexpr unsigned capacity = longInterval + longInterval / longBlock + longBlock;
    static constexpr unsigned prime = 8191;
    bool productsBySlot[capacity]{};
    unsigned used = 0;
    std::unique_ptr<Buffer<u32>> table;

    void initChecks() {
        if (!guarded) return;
        if (gpu.statsBits || gpu.wantROE || gpu.N != (10u << 20) || gpu.nW != 8 ||
            gpu.WIDTH != 1024 || gpu.BIG_H != 5120 || gpu.bufStatsCarry.size < 12*capacity)
            throw std::runtime_error("unsupported checksum configuration");
        table = std::make_unique<Buffer<u32>>(nullptr, &gpu.queue, guard::n);
        table->write(guard::weights());
        gpu.kfftP.setFixedArgs(5, *table);
        gpu.kCarryA.setFixedArgs(5, *table);
        gpu.kCarryM.setFixedArgs(5, *table);
        gpu.kCarryFused.setFixedArgs(8, *table);
    }

    void beginChecks(unsigned count = 2) {
        if (!guarded) return;
        if (count > capacity) throw std::runtime_error("interval exceeds checksum capacity");
        used = 0;
        gpu.bufStatsCarry.zero(12*count);
    }

    void track(bool product) {
        if (!guarded) return;
        if (used >= capacity) throw std::runtime_error("checksum overflow");
        gpu.carryPos = used;
        productsBySlot[used++] = product;
    }

    // Per operation: input A, optional input B, and the raw convolution.
    // Each slot has a small sum, two packed group counts, and the low and
    // high 16-bit subtotals of the independent field.
    struct CheckFailure : std::runtime_error {
        unsigned slot, discrepancy, nearLimit, wide;
        CheckFailure(unsigned k, unsigned delta, unsigned alerts, unsigned other) :
            std::runtime_error("arithmetic check failed"), slot(k), discrepancy(delta),
            nearLimit(alerts), wide(other) {}
    };

    void finishChecks(unsigned expected) {
        if (!guarded) return;
        if (used != expected) throw std::runtime_error("missing checked operations");
        const auto raw = gpu.bufStatsCarry.read(12*used);
        gpu.carryPos = 0;
        auto word = [&](unsigned i) { return std::bit_cast<u32>(raw[i]); };
        constexpr unsigned groups = guard::n / (2*8*32);
        auto value = [&](unsigned offset) {
            if ((word(offset+1) & 65535u) != groups || word(offset) > groups*(prime-1) ||
                word(offset+2) > groups*65535u || word(offset+3) > groups*65535u)
                throw std::runtime_error("incomplete checksum contribution");
            return word(offset) % prime;
        };
        auto wide = [&](unsigned offset) {
            return (word(offset+2) + (u64(word(offset+3)) << 16)) % guard::field;
        };
        for (unsigned k = 0; k < used; ++k) {
            const unsigned start = 12*k;
            const auto a = value(start);
            const unsigned other = productsBySlot[k] ? start+4 : start;
            const auto b = value(other);
            if (!productsBySlot[k] && (word(start+4) || word(start+5) || word(start+6) || word(start+7)))
                throw std::runtime_error("unexpected second operand");
            const auto c = value(start+8);
            const auto delta = (c + prime - (a*b)%prime)%prime;
            const auto product = wide(start)*wide(other) % guard::field;
            const u32 second = (wide(start+8) + guard::field - product) % guard::field;
            const auto alerts = word(start+9) >> 16;
            if (delta || second || alerts) {
                std::fprintf(stderr, "CHECKSUM operation=%u a=%u b=%u c=%u near=%u wide=%u discrepancy=%u\n",
                             k, a, b, c, alerts, second, delta);
                throw CheckFailure(k, delta, alerts, second);
            }
        }
        std::printf("CHECKED %u discrepancy=0\n", used);
    }

    void squares(Buffer<Word>& buf, unsigned count, bool tripleLast = false) {
        auto lead = Gpu::LEAD_NONE;
        for (unsigned j = 1; j <= count; ++j) {
            auto next = gpu.useLongCarry || j == count ? Gpu::LEAD_NONE : Gpu::LEAD_WIDTH;
            track(false);
            gpu.square(buf, buf, lead, next, tripleLast && j == count);
            lead = next;
        }
        gpu.queue.finish();
    }

    void endpoint(unsigned step, const char *name, Words& value) {
        const fs::path file = std::string(name) + "-" + std::to_string(step) + ".bin";
        if (compare) expect(value, loadValue(file), name);
        else saveValue(file, value);
    }

    void segment(unsigned start, unsigned steps, bool warmup, unsigned spacing = block) {
        if (spacing <= phase || !steps || steps % spacing)
            throw std::invalid_argument("invalid product spacing");
        const unsigned operations = steps + steps / spacing + spacing;
        Clock::duration advance{}, products{}, rest{};
        const auto begin = Clock::now();
        beginChecks(operations);
        advance += Clock::now() - begin;
        for (unsigned k = spacing; k <= steps; k += spacing) {
            const auto before = Clock::now();
            squares(gpu.bufData, spacing);
            const auto after = Clock::now();
            advance += after - before;
            if (k == steps) gpu.bufStage << gpu.bufCheck;
            track(true);
            gpu.modMul(gpu.bufCheck, gpu.bufData);
            gpu.queue.finish();
            const auto stop = Clock::now();
            products += stop - after;
#ifdef CUDA_BACKEND
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
#else
            // Limit local GPU duty cycle, including during JIT warmup.
            auto pause = std::min(stop - before, Clock::duration(std::chrono::milliseconds(350)));
            std::this_thread::sleep_for(3 * pause);
#endif
            rest += Clock::now() - stop;
        }
        // The seed stays 3^(2^phase) for both choices of product spacing.
        const auto verify = Clock::now();
        squares(gpu.bufStage, spacing - phase, true);
        squares(gpu.bufStage, phase);
        const auto read = Clock::now();
        finishChecks(operations);
        auto d = gpu.readCheck();
        validate(d);
        expect(gpu.readAndCompress(gpu.bufStage), d, "cumulative base-3 identity");
        auto x = gpu.readData();
        validate(x);
        const auto stop = Clock::now();
        if (warmup) {
            expect(x, power3(1u << (phase + block)), "GMP first residue");
            expect(d, power3((1u << phase) + (1u << (phase + block))), "GMP first product");
            return;
        }
        const auto step = start + steps;
        endpoint(step, "residue", x);
        endpoint(step, "product", d);
        std::printf("INTERVAL %u %.5f %.5f %.5f %.5f %.5f %.5f %.5f\n",
                    step, ms(advance), ms(products), ms(read-verify), ms(stop-read),
                    ms(stop-begin-rest), ms(rest), ms(Clock::now()-stop));
    }

    void reset(const Words& seed) {
        gpu.writeIn(gpu.bufData, seed);
        gpu.writeIn(gpu.bufCheck, seed);
        gpu.queue.finish();
        expect(gpu.readData(), seed, "seed residue");
        expect(gpu.readCheck(), seed, "seed product");
    }

    // Regression only. The caller discards every flagged result and replays
    // the same operations from the untouched input on a separate stock build.
    void control(bool recovery) {
        if (recovery == guarded || (!guarded && gpu.N != (11u << 20)))
            throw std::runtime_error("wrong test plan");
        const auto input = aliasInput();
        const auto x = asInteger(input);
        const auto square = reducedProduct(x, x);
        const mpz_class twiceQ = 2 * ((mpz_class(1)<<31)-1) * ((mpz_class(1)<<61)-1);
        for (unsigned test = 0; test < 3; ++test) {
            const bool multiply = test == 2;
            const unsigned count = test == 1 ? 2 : 1;
            auto other = input;
            if (multiply) ++other[0];
            const auto start = Clock::now();
            gpu.writeIn(gpu.bufData, input);
            if (multiply) gpu.writeIn(gpu.bufCheck, other);
            beginChecks();
            if (multiply) {
                track(true);
                gpu.modMul(gpu.bufCheck, gpu.bufData);
                gpu.queue.finish();
            } else {
                squares(gpu.bufData, count);
            }
            try {
                finishChecks(count);
                if (guarded) throw std::runtime_error("accepted silent alias");
            } catch (const CheckFailure& failure) {
                if (failure.slot || failure.discrepancy != 1082 || failure.nearLimit ||
                    failure.wide != 536870383u) throw;
            }
            const auto result = multiply ? gpu.readCheck() : gpu.readData();
            const auto elapsed = ms(Clock::now()-start);
            validate(result);
            mpz_class expected = multiply ? reducedProduct(x, x+1) : square;
            if (guarded) expected -= twiceQ;
            if (count == 2) expected = reducedProduct(expected, expected);
            if (asInteger(result) != expected)
                throw std::runtime_error("unexpected control result");
            std::printf("CONTROL %s %u %.4f ms\n", guarded ? "rejected" : "recovered", test, elapsed);
            std::this_thread::sleep_for(std::chrono::milliseconds(300));
        }
    }

    void pairedControl(Band shape) {
        const unsigned multiple = shape == Band::evenDisplacement ? 2 : 1;
        const mpz_class displacement = multiple * ((mpz_class(1)<<31)-1) * ((mpz_class(1)<<61)-1);
        const unsigned length = shape == Band::signedUnit ? 65536 : 131072;
        for (unsigned separation : {262145u, 262158u}) {
            const auto input = cancellingInput(separation, length, shape);
            const auto x = asInteger(input);
            mpz_class expected = reducedProduct(x, x);
            if (guarded) {
                const unsigned low = 39*(length-1);
                expected += (displacement << (low+39*separation)) - (displacement << low);
            }
            const auto start = Clock::now();
            gpu.writeIn(gpu.bufData, input);
            beginChecks();
            squares(gpu.bufData, 1);
            try {
                finishChecks(1);
                if (guarded) throw std::runtime_error("accepted paired alias");
            } catch (const CheckFailure& failure) {
                const unsigned low = 11*(length-1);
                const u64 diff = guard::power(guard::root, low + 11*separation) + guard::field
                               - guard::power(guard::root, low);
                const u64 qMod = mpz_fdiv_ui(displacement.get_mpz_t(), guard::field);
                if (failure.slot || failure.discrepancy || bool(failure.nearLimit) != (shape == Band::flat) ||
                    !failure.wide || failure.wide != (diff % guard::field)*qMod % guard::field) throw;
            }
            const auto result = gpu.readData();
            const auto elapsed = ms(Clock::now()-start);
            validate(result);
            if (asInteger(result) != expected)
                throw std::runtime_error("paired error differs from the predicted displacement");
            std::printf("PAIRED %s %u %u %.4f ms\n", guarded ? "rejected" : "recovered",
                        separation, length, elapsed);
            std::this_thread::sleep_for(std::chrono::milliseconds(300));
        }
    }

    static int run(int argc, char** argv) {
        const bool layoutTrial = argc == 4;
        if (!layoutTrial && argc != 3) throw std::invalid_argument("expected plan and reference mode");
        const std::string_view layout = layoutTrial ? argv[3] : "0";
        if (layout != "0" && layout != "1") throw std::invalid_argument("unsupported layout");
        const auto begin = Clock::now();
        const FFTConfig plan{argv[1]};
        const unsigned size = plan.size() >> 20;
        if (guarded && size != 10) throw std::runtime_error("checksum plan requires 10M");
        if ((size != 10 && size != 11) || plan.spec() != argv[1] || !plan.isPfa() ||
            plan.shape.fft_type != FFT3161 || exponent > plan.maxExp())
            throw std::runtime_error("invalid checked plan");
        Args args;
        args.proofResultDir = args.proofToVerifyDir = args.cacheDir = ".";
#ifdef CUDA_BACKEND
        args.useCache = true;
        if (size == 10 && (guarded || layoutTrial)) {
            // Captured graphs replay their original checksum slot.
            args.flags["GRAPHS"] = "0";
            args.flags["INPLACE"] = std::string(layout);
        }
#endif
        args.setDefaults();
        if (size == 10) {
            args.flags["TAIL_KERNELS"] = "0";
            args.flags["TAIL_TRIGS31"] = "0";
        }
        Context context(getDevice(args.device));
        Background background;
        TrigBufCache cache(&context);
        GpuCommon shared{&context, &args, &cache, &background};
        auto gpu = Gpu::make(exponent, shared, plan);
#ifdef CUDA_BACKEND
        std::printf("CUDA_OPTIONS graphs=%d inplace=%u long_carry=%d cache=%d\n",
                    int(gpu->use_graphs), gpu->in_place, int(gpu->useLongCarry), int(args.useCache));
        if (size == 10 && (guarded || layoutTrial) &&
            (gpu->use_graphs || gpu->in_place != unsigned(layout == "1")))
            throw std::runtime_error("unexpected CUDA checksum configuration");
#endif
        if (gpu->tail_single_wide != (size == 10) || !gpu->tail_single_kernel || gpu->useLongCarry)
            throw std::runtime_error("unexpected tail or carry configuration");
        const std::string_view mode = argv[2];
        CheckedBlock job{*gpu, mode == "compare"};
        job.initChecks();
        if (mode == "alias" || mode == "recover") {
            job.control(mode == "recover");
            job.pairedControl(Band::flat);
            job.pairedControl(Band::signedUnit);
            if (layoutTrial) job.pairedControl(Band::evenDisplacement);
            return 0;
        }
        if (mode != "record" && mode != "compare") throw std::invalid_argument("unknown mode");
        const auto seed = power3(1u << phase);
        job.reset(seed);
        job.segment(phase, block, true);
        const auto ready = Clock::now();
        job.reset(seed);
        std::printf("READY %u %u %.5f %.5f\n", exponent, size, ms(ready-begin), ms(Clock::now()-ready));
        job.segment(phase, interval, false);
        job.segment(phase+interval, interval, false);
        if (layoutTrial) {
            std::printf("BEGIN_LONG %u %u\n", longBlock, longInterval);
            job.reset(seed);
            job.segment(phase, longInterval, false, longBlock);
        }
        return 0;
    }
};

int run(int argc, char** argv) { return CheckedBlock::run(argc, argv); }
"""


def checked_source(folder: Path, original: str, *, guard=False) -> str:
    """Put the two driver headers beside the main translation unit."""
    # Reuse the pinned worker's canonical full-register validation and file format.
    includes = original[original.index('#include "Args.h"'):original.index("namespace {")]
    helpers = original[original.index("void validate("):original.index("struct CheckedBlock")]
    main = original[original.index("int main("):]
    mode = f"constexpr bool guarded = {str(guard).lower()};\n"
    headers = ("mersenne_native_alias.hpp", "mersenne_native_weights.hpp")
    for name in headers:
        copyfile(Path(__file__).with_name(name), folder / name)
    local_includes = "".join(f'#include "{name}"\n' for name in headers)
    return (includes + '#include "state.h"\n#include <gmpxx.h>\n#include <random>\nnamespace {\n'
            + CONSTANTS + mode + helpers + local_includes + DRIVER + main)


def compile_checked(folder, stock, *, guard=False):
    original, bundle = metal_source(9)
    source = checked_source(folder, original, guard=guard)
    return compile_driver(folder, source, bundle, stock=stock, guard=guard)


def results(log, size, compare, *, guard=False, verbose=True):
    if f"FFT: {size}M {PLANS[f'{size}x1024']} " not in log:
        raise ValueError("unexpected FFT configuration")
    checks = [line for line in log.splitlines() if line.startswith("CHECKED ")]
    expected_checks = [f"CHECKED {n} discrepancy=0" for n in (17, 80, 80)] if guard else []
    if checks != expected_checks:
        raise ValueError("unexpected checksum records")
    records = []
    for line in log.splitlines():
        if verbose and line.startswith(("READY ", "INTERVAL ")):
            print(line, flush=True)
        if line.startswith("INTERVAL "):
            _, step, *data = line.split()
            times = [float(s) for s in data]
            if len(times) != 7 or not all(isfinite(t) and t > 0 for t in times):
                raise ValueError("invalid timing")
            if abs(sum(times[:4]) - times[4]) > 1:
                raise ValueError("inconsistent active time")
            records.append((int(step), times[4] / INTERVAL))
    if tuple(step for step, _ in records) != ENDPOINTS:
        raise ValueError("incomplete checked intervals")
    passes = [line[5:] for line in log.splitlines() if line.startswith("PASS ")]
    seed = ["seed residue", "seed product"]
    identity = ["cumulative base-3 identity"]
    expected = seed + identity + ["GMP first residue", "GMP first product"] + seed
    expected += (identity + (["residue", "product"] if compare else [])) * 2
    ready = [line.split()[:3] for line in log.splitlines() if line.startswith("READY ")]
    if passes != expected or ready != [["READY", str(CANDIDATE), str(size)]]:
        raise ValueError("missing register comparison or incorrect exponent")
    return [t for _, t in records]


def validate_controls(log, size, *, even=False):
    result = {10: "rejected", 11: "recovered"}[size]
    rows = [line for line in log.splitlines() if line.startswith("CONTROL ")]
    pairs = [line for line in log.splitlines() if line.startswith("PAIRED ")]
    discrepancies = [line for line in log.splitlines() if line.startswith("CHECKSUM ")]
    for line in discrepancies + rows + pairs:
        print(line, flush=True)
    lengths = [131072, 65536, 131072] if even else [131072, 65536]
    expected = ["1082"]*3 + ["0"]*(2*len(lengths)) if size == 10 else []
    if [line.split("discrepancy=")[-1] for line in discrepancies] != expected:
        raise ValueError("unexpected alias check")
    cases = [0, 1, 2] + [262145, 262158]*len(lengths)
    if [row.split()[1:3] for row in rows + pairs] != [[result, str(i)] for i in cases]:
        raise ValueError("incomplete control or failed fallback")
    if [int(row.split()[3]) for row in pairs] != [n for n in lengths for _ in range(2)]:
        raise ValueError("missing paired control")
    print(f"PASS {size}M {result} all {len(cases)} controls", flush=True)


def controls(folder, binaries):
    for size, mode in ((10, "alias"), (11, "recover")):
        check_host()
        plan = PLANS[f"{size}x1024"]
        log = run_worker([binaries[size], plan, mode], folder, limit=55)
        validate_controls(log, size)


def compare_plans(folder, binaries, *, guard=False, reference=None):
    from mersenne_native_reference import verify
    times = {10: [], 11: []}
    with tempfile.TemporaryDirectory(dir=folder) as scratch:
        endpoints = reference if reference is not None else scratch
        if reference is not None:
            verify(endpoints)
        for visit, size in enumerate((11, 10, 10, 11)):
            check_host()
            mode = "compare" if visit or reference is not None else "record"
            plan = PLANS[f"{size}x1024"]
            start = monotonic()
            log = run_worker([binaries[size], plan, mode], endpoints, limit=45)
            elapsed = monotonic() - start
            pair = results(log, size, mode == "compare", guard=guard and size == 10)
            if mode == "record":
                verify(endpoints)
            print(f"PASS {size}M {mode} {pair} ms/step, process {elapsed:.3f} s", flush=True)
            times[size].append(pair)
    for index, label in enumerate(("initial", "dense")):
        new, stock = (mean(pair[index] for pair in times[size]) for size in (10, 11))
        print(f"{label} 10M {new:.4f} 11M {stock:.4f} ms/step, saving {1-new/stock:.3%}")
    new, stock = (mean(x for pair in times[size] for x in pair) for size in (10, 11))
    print(f"combined 10M {new:.4f} 11M {stock:.4f} ms/step, saving {1-new/stock:.3%}")
    return times


def experiment(folder, *, guard=False, replay=False):
    if not __debug__:
        raise RuntimeError("source digest checks require assertions")
    with (ARCHIVE / f"prp-{EXPONENT}/worker.lock").open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        binaries = {10: compile_checked(folder, stock=False, guard=guard),
                    11: compile_checked(folder, stock=True)}
        reference = None
        if guard:
            controls(folder, binaries)
        if replay:
            from mersenne_native_reference import generate
            reference = folder / "reference"
            generate(reference)
        return compare_plans(folder, binaries, guard=guard, reference=reference)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--guard", action="store_true",
                        help="check every operation and exercise recovery on constructed errors")
    parser.add_argument("--replay-gmp", action="store_true",
                        help="regenerate the four independent GMP checkpoints before comparison")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as scratch:
        experiment(Path(scratch).resolve(), guard=args.guard, replay=args.replay_gmp)
