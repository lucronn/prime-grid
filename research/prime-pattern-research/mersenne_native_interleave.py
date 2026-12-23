"""Paired full-width T4 arithmetic with resident PRPLL plans and short clock samples."""

from math import isfinite
from statistics import mean

from mersenne_native_checked import CANDIDATE, INTERVAL, PLANS, results

# The stock FP32 + GF31 + GF61 control is local to the resident CUDA drivers.
TRANSFORMS = {**PLANS, "8x1024": "4:1K:8:512:101"}

# Size, in-place storage, lines per carry group, second stream. Graphs for single stream.
CONFIGS = (
    (11, 1, 2, 0), (10, 0, 2, 0),
    (11, 0, 2, 0), (10, 1, 2, 0),
    (11, 0, 1, 0), (10, 0, 1, 0),
    (11, 0, 2, 1), (10, 0, 2, 1),
)
WARMUP = 2
SELECT = 16
BLOCKS = 32
LONG_HASHES = {
    "residue": "b4f018e88ccf49ea1ce378d5447a3221b23ded515f1e134a6a56f14f6dd0ab9e",
    "product": "0e03210b1dbb83ae2975b5627ff8daf14c42017056d4686101b8822185e23d78",
}


def schedule():
    # Keep the main comparison adjacent. Rotate pairs and reverse the entire
    # order every second block so each plan goes first equally often.
    order = list(range(len(CONFIGS)))
    for block in range(BLOCKS):
        shift = 2 * ((block // 2) % (len(order) // 2))
        row = order[shift:] + order[:shift]
        yield row[::-1] if block % 2 else row


def resident_driver(source, *, settings=CONFIGS, driver=None):
    configs = []
    for size, inplace, wmul, multi in settings:
        spec = TRANSFORMS[f"{size}x1024"]
        configs.append(f'{{"{spec}", {size}, {inplace}, {wmul}, {multi}}}')
    if driver is None:
        rows = ["{" + ", ".join(map(str, order)) + "}" for order in schedule()]
        body = RESIDENT.replace("@SCHEDULE@", ",\n            ".join(rows))
    else:
        body = RESIDENT[:RESIDENT.index("    void advance(")] + driver
    body = body.replace("@CONFIGS@", ",\n            ".join(configs))
    start = source.index("    static int run(")
    end = source.index("\n};\n\nint run(", start)
    return "#include <dlfcn.h>\n" + source[:start] + body + source[end:]


RESIDENT = r"""
    struct Clocks {
        void* library = dlopen("libnvidia-ml.so.1", RTLD_NOW);
        using Device = struct nvmlDevice_st*;
        Device device{};
        using GetClock = int (*)(Device, int, unsigned*);
        GetClock getClock{};

        Clocks() {
            if (!library) throw std::runtime_error("NVML unavailable");
            auto init = reinterpret_cast<int (*)()>(dlsym(library, "nvmlInit_v2"));
            auto handle = reinterpret_cast<int (*)(unsigned, Device*)>(
                dlsym(library, "nvmlDeviceGetHandleByIndex_v2"));
            getClock = reinterpret_cast<GetClock>(dlsym(library, "nvmlDeviceGetClockInfo"));
            if (!init || !handle || !getClock || init() || handle(0, &device))
                throw std::runtime_error("failed to initialize clocks");
        }

        unsigned mhz(int domain) {
            unsigned value{};
            if (getClock(device, domain, &value) || !value)
                throw std::runtime_error("failed to sample clock");
            return value;
        }
    };

    struct Plan {
        const char* spec;
        unsigned size, inplace, wmul, multi;
    };

    static std::unique_ptr<Gpu> prepare(const Plan& plan, GpuCommon shared) {
        const FFTConfig fft{plan.spec};
        if (fft.size() != (plan.size << 20) || fft.spec() != plan.spec || !fft.isPfa() ||
            fft.shape.fft_type != FFT3161 || exponent > fft.maxExp())
            throw std::runtime_error("invalid transform");
        std::vector<KeyVal> flags{
            {"GRAPHS", plan.multi ? "0" : "1"}, {"MULTI_Q", std::to_string(plan.multi)},
            {"WMUL", std::to_string(plan.wmul)}, {"INPLACE", std::to_string(plan.inplace)}
        };
        if (plan.size == 10) {
            flags.emplace_back("TAIL_KERNELS", "0");
            flags.emplace_back("TAIL_TRIGS31", "0");
        }
        auto card = Gpu::make(exponent, shared, fft, flags);
        if (card->tail_single_wide != (plan.size == 10) || !card->tail_single_kernel ||
            card->useLongCarry || card->statsBits || card->wantROE || card->l2_striping ||
            card->zero_q || card->multi_q != plan.multi || card->auxQueues.size() != plan.multi ||
            card->in_place != plan.inplace || card->wmul != plan.wmul ||
            card->use_graphs != !plan.multi)
            throw std::runtime_error("unexpected effective CUDA configuration");
        return card;
    }

    void resources(unsigned index) {
        if (gpu.graph_square[1].isRecorded() != gpu.use_graphs)
            throw std::runtime_error("incorrect graph recording");
        std::printf("PLAN %u %u %u %u %u %d\n", index, unsigned(gpu.N >> 20), gpu.in_place,
                    gpu.wmul, gpu.multi_q, int(gpu.use_graphs));
        auto record = [&](const char* name, Kernel& kernel) {
            if (!kernel.isLoaded()) throw std::runtime_error(std::string("not loaded: ") + name);
            const auto r = cudaKernelResources(kernel.handle());
            std::printf("KERNEL %u %s %d %d %d %d\n", index, name, r.regs, r.localBytes,
                        r.sharedBytes, r.threads);
        };
        record("carry", gpu.kCarryFused);
        record("in31", gpu.kfftMidInGF31);
        record("out31", gpu.kfftMidOutGF31);
        record("square31", gpu.ktailSquareGF31);
        record("product31", gpu.ktailMulGF31);
        record("in61", gpu.kfftMidInGF61);
        record("out61", gpu.kfftMidOutGF61);
        record("square61", gpu.ktailSquareGF61);
        record("product61", gpu.ktailMulGF61);
    }

    void advance(unsigned round, unsigned index, Clocks& clocks) {
        // Save the penultimate product for the final check outside the timing.
        if ((round + 1) * longBlock == longInterval) {
            gpu.bufStage << gpu.bufCheck;
            gpu.queue.finish();
        }
        const auto memory = clocks.mhz(2);
        const auto sm = clocks.mhz(1);
        const auto start = Clock::now();
        squares(gpu.bufData, longBlock);
        const auto middle = Clock::now();
        gpu.modMul(gpu.bufCheck, gpu.bufData);
        gpu.queue.finish();
        const auto stop = Clock::now();
        const auto smAfter = clocks.mhz(1);
        std::printf("BLOCK %u %u %.6f %.6f %u %u %u %u\n", round, index,
                    ms(middle-start), ms(stop-middle), sm, smAfter, memory, clocks.mhz(2));
    }

    void finish(unsigned index) {
        const auto start = Clock::now();
        squares(gpu.bufStage, longBlock-phase, true);
        squares(gpu.bufStage, phase);
        const auto read = Clock::now();
        auto d = gpu.readCheck();
        validate(d);
        expect(gpu.readAndCompress(gpu.bufStage), d, "cumulative base-3 identity");
        auto x = gpu.readData();
        validate(x);
        const auto stop = Clock::now();
        endpoint(phase+longInterval, "residue", x);
        endpoint(phase+longInterval, "product", d);
        std::printf("END %u %u %.6f %.6f\n", index, phase+longInterval, ms(read-start), ms(stop-read));
    }

    static int run(int, char**) {
        constexpr Plan plans[] = {
            @CONFIGS@
        };
        constexpr unsigned order[][std::size(plans)] = {
            @SCHEDULE@
        };
        static_assert(std::size(order)*longBlock == longInterval);
        Clocks clocks;
        Args args;
        args.proofResultDir = args.proofToVerifyDir = args.cacheDir = ".";
        args.useCache = true;
        args.setDefaults();
        Context context(getDevice(args.device));
        Background background;
        TrigBufCache cache(&context);
        GpuCommon shared{&context, &args, &cache, &background};
        std::vector<std::unique_ptr<Gpu>> cards;
        const auto seed = power3(1u << phase);
        for (unsigned i = 0; i < std::size(plans); ++i) {
            std::printf("WARM %u\n", i);
            cards.push_back(prepare(plans[i], shared));
            auto& card = *cards.back();
            CheckedBlock job{card, i != 0};
            job.reset(seed);
            job.segment(phase, block, true);
            job.reset(seed);
            std::printf("READY %u %u\n", exponent, plans[i].size);
            job.segment(phase, interval, false);
            job.segment(phase+interval, interval, false);
            job.resources(i);
            card.writeIn(card.bufData, seed);
            card.bufCheck << card.bufData;
            card.queue.finish();
        }
        for (unsigned round = 0; round < std::size(order); ++round)
            for (unsigned index : order[round])
                CheckedBlock{*cards[index], index != 0}.advance(round, index, clocks);
        for (unsigned i = 0; i < cards.size(); ++i)
            CheckedBlock{*cards[i], i != 0}.finish(i);
        return 0;
    }
"""


def _durations(values):
    times = tuple(map(float, values))
    if len(times) != 2 or not all(isfinite(t) and t > 0 for t in times):
        raise ValueError("invalid measured stage duration")
    return times


def validate_warmups(log, configs, *, check=None):
    logs = log.split("WARM ")
    if len(logs) != 1 + len(configs):
        raise ValueError("missing warmup")
    for i, ((size, inplace, wmul, multi), piece) in enumerate(zip(configs, logs[1:], strict=True)):
        warm, marker, tail = piece.partition("PLAN ")
        if not marker or warm.splitlines()[0] != str(i):
            raise ValueError("unexpected warmup order")
        if check is None:
            results(warm, size, i != 0, verbose=False)
        else:
            check(warm, size)
        if tail.splitlines()[0] != f"{i} {size} {inplace} {wmul} {multi} {1-multi}":
            raise ValueError("wrong effective configuration")
        kernels = [line.split() for line in tail.splitlines() if line.startswith("KERNEL ")]
        expected = ["carry", "in31", "out31", "square31", "product31",
                    "in61", "out61", "square61", "product61"]
        if size == 8:
            expected += ["in32", "out32", "square32", "product32"]
        if any(len(row) != 7 for row in kernels) or [row[2] for row in kernels] != expected:
            raise ValueError("incorrect kernel inventory")
        for _, index, name, regs, local, shared, threads in kernels:
            if index != str(i) or min(int(regs), int(threads)) <= 0 or min(int(local), int(shared)) < 0:
                raise ValueError("invalid kernel resource measurement")
            if size == 8 and int(threads) != (256 if name == "carry" else 128):
                raise ValueError("unexpected hybrid workgroup size")


def _parse(log):
    validate_warmups(log, CONFIGS)
    rows = [line.split() for line in log.splitlines() if line.startswith("BLOCK ")]
    samples = [[] for _ in CONFIGS]
    expected_order = [(b, i) for b, order in enumerate(schedule()) for i in order]
    for row, (block, i) in zip(rows, expected_order, strict=True):
        _, ordinal, index, squares, product, sm0, sm1, mem0, mem1 = row
        clocks = tuple(map(int, (sm0, sm1, mem0, mem1)))
        if (int(ordinal), int(index)) != (block, i) or min(clocks) <= 0:
            raise ValueError("wrong block order or invalid clock")
        samples[i].append((*_durations((squares, product)), *clocks))

    after = log.rsplit("BLOCK ", 1)[-1].splitlines()
    checks = [line[5:] for line in after if line.startswith("PASS ")]
    identity = ["cumulative base-3 identity"]
    if checks != identity + (identity + ["residue", "product"]) * (len(CONFIGS)-1):
        raise ValueError("missing cumulative or full-width comparison")
    ends = [line.split() for line in after if line.startswith("END ")]
    final = []
    for i, row in zip(range(len(CONFIGS)), ends, strict=True):
        if row[:3] != ["END", str(i), "2053"]:
            raise ValueError("invalid final endpoint")
        final.append(_durations(row[3:]))
    return samples, final


def check_prices(samples, standard, experimental):
    """Price the previous single and overlapping check schedules at each measured rate."""
    span = CANDIDATE / 1024
    split = WARMUP + SELECT
    for name, section in (("selection", slice(WARMUP, split)), ("held-out", slice(split, None)),
                          ("pooled", slice(WARMUP, None))):
        def rate(index, squares, products):
            data = samples[index][section]
            square = mean(row[0] for row in data) / INTERVAL
            product = mean(row[1] for row in data)
            return square + (squares * square + products * product) / span

        single = rate(standard, 800, 500)
        multiple = rate(experimental, 8800, 2978)
        print(f"{name} projected ms/step, single 11M {single:.6f}, overlapping 10M {multiple:.6f}, "
              f"saving {1-multiple/single:.3%}, margin {(single-multiple)*span/1000:.2f} s/span")


def verify_interleave(report):
    trial, = report["trials"]
    if trial["mode"] != "interleave" or report["long_hashes"] != LONG_HASHES:
        raise ValueError("missing interleaved trial or changed 2053 registers")
    samples, final = _parse(trial["log"])
    print(f"PASS {len(CONFIGS)} plans, four GMP registers each, both historical long registers")
    print("plan, settings, square ms, product ms, verify ms, read ms, first and held-out ms/step, mean SM MHz")
    select, held = [], []
    for i, (config, data) in enumerate(zip(CONFIGS, samples, strict=True)):
        timed = data[WARMUP:]
        cost = [(s+p)/INTERVAL for s, p, *_ in timed]
        select.append(mean(cost[:SELECT]))
        held.append(cost[SELECT:])
        square = mean(row[0] for row in timed) / INTERVAL
        product = mean(row[1] for row in timed)
        sm = mean((row[2]+row[3])/2 for row in timed)
        print(i, config, *(f"{x:.5f}" for x in (square, product, *final[i], select[i], mean(held[i]), sm)))
    winners = [min((i for i, c in enumerate(CONFIGS) if c[0] == size), key=select.__getitem__)
               for size in (11, 10)]
    orders = list(schedule())[WARMUP+SELECT:]
    for name, (base, candidate) in (("primary", (0, 1)), ("selected", winners), ("11M layout", (0, 2))):
        x, y = held[base], held[candidate]
        wins = sum(t < b for b, t in zip(x, y))
        earlier = [order.index(base) < order.index(candidate) for order in orders]
        by_order = []
        for base_first in (True, False):
            indices = [i for i, first in enumerate(earlier) if first == base_first]
            by_order.append(1 - sum(y[i] for i in indices) / sum(x[i] for i in indices))
        print(f"{name} {candidate} vs {base}, held-out savings {1-mean(y)/mean(x):.3%}, "
              f"wins {wins}/{len(x)}, baseline first {by_order[0]:.3%}, candidate first {by_order[1]:.3%}")
    check_prices(samples, *winners)
    return samples, final
