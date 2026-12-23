"""Test geometric proof-point checks and fixed T4 plans on a fresh trajectory."""

from itertools import permutations
from math import isfinite, log
import re
from statistics import mean

from mersenne_native_interleave import CONFIGS, LONG_HASHES, resident_driver, validate_warmups

PLANS = tuple(CONFIGS[i] for i in (0, 2, 7))
FIRST = 192
SPACING = 1056
CHUNK = 176
SPLITS = SPACING // CHUNK
BLOCKS = 6
END = 2053 + FIRST + BLOCKS * SPACING
ROWS = (1, 1, 3)


def schedule():
    # Each block sees all orders and each order handles one end-of-block update.
    orders = list(permutations(range(3)))
    for offset in range(BLOCKS):
        yield from orders[offset:] + orders[:offset]


def geometric_driver(source):
    order = ["{" + ", ".join(map(str, row)) + "}" for row in schedule()]
    driver = DRIVER.replace("@ORDER@", ",\n            ".join(order))
    return resident_driver(source, settings=PLANS, driver=driver)


DRIVER = r"""
    using Products = std::vector<Buffer<Word>>;
    static constexpr unsigned first = 192, spacing = 1056, chunk = 176;
    static constexpr unsigned divisions = spacing / chunk, gaps = 6;
    static constexpr unsigned endStep = phase + longInterval + first + gaps*spacing;
    static_assert(spacing % 2 == 0 && spacing == chunk*divisions && endStep == 8581);
    static_assert(first + 2*gaps <= spacing);

    void start(const Words& seed, unsigned index, Products& products) {
        gpu.writeIn(gpu.bufData, seed);
        gpu.queue.finish();
        expect(gpu.readData(), seed, "dense seed");
        gpu.bufStage << gpu.bufData;
        const unsigned count = index == 2 ? 3 : 1;
        products.reserve(count);
        for (unsigned k = 0; k < count; ++k)
            products.emplace_back(nullptr, &gpu.queue, gpu.bufData.size);
        gpu.queue.finish();
        const auto before = Clock::now();
        squares(gpu.bufData, first);
        const auto copy = Clock::now();
        for (auto& product : products) product << gpu.bufData;
        gpu.queue.finish();
        std::printf("FIRST %u %.6f %.6f\n", index, ms(copy-before), ms(Clock::now()-copy));
    }

    void advance(unsigned round, unsigned index, Products& products, Clocks& clocks) {
        unsigned readings[4];
        const unsigned offset = round % divisions;
        auto lead = offset ? Gpu::LEAD_WIDTH : Gpu::LEAD_NONE;
        const bool materialize = offset + 1 == divisions;
        const auto begin = Clock::now();
        for (unsigned step = 1; step <= chunk; ++step) {
            auto next = materialize && step == chunk ? Gpu::LEAD_NONE : Gpu::LEAD_WIDTH;
            gpu.square(gpu.bufData, gpu.bufData, lead, next);
            lead = next;
            if (step % 44 == 0) {
                gpu.queue.finish();
                readings[step/44 - 1] = clocks.mhz(1);
            }
        }
        const auto stop = Clock::now();
        double update = 0;
        if (materialize && round+1 < gaps*divisions) {
            // Re-read the immutable sample independently for each row.
            for (unsigned k = 0; k < products.size(); ++k) {
                if (k) squares(products[k], k);
                gpu.modMul(products[k], gpu.bufData);
            }
            gpu.queue.finish();
            update = ms(Clock::now()-stop);
        }
        std::printf("BLOCK %u %u %.6f %.6f %u %u %u %u %u\n", round, index,
                    ms(stop-begin), update, readings[0], readings[1], readings[2], readings[3],
                    clocks.mhz(2));
    }

    void finish(unsigned index, Products& products, Words& unit0, Words& unit1) {
        const auto start = Clock::now();
        auto x = gpu.readData();
        validate(x);
        const double read = ms(Clock::now()-start);
        endpoint(endStep, "residue", x);
        for (unsigned k = 0; k < products.size(); ++k) {
            auto& left = products[k];
            auto& right = gpu.bufCheck;
            const auto before = Clock::now();
            right << left;
            if (k) squares(left, k);
            gpu.modMul(left, gpu.bufData);
            const auto d = first + k*gaps;
            squares(right, spacing-d);
            gpu.modMul(right, gpu.bufStage);
            squares(right, d);
            const auto download = Clock::now();
            auto value = gpu.readAndCompress(left);
            validate(value);
            expect(gpu.readCheck(), value, "geometric identity");
            const auto done = Clock::now();
            if (!k) {
                if (index == 2) unit0 = value;
                endpoint(endStep, "product", value);
            } else {
                if (k == 1) unit1 = value;
                saveValue(k == 1 ? "row1-8581.bin" : "row2-8581.bin", value);
            }
            std::printf("ROW %u %u %.6f %.6f\n", index, k, ms(download-before), ms(done-download));
        }
        std::printf("END %u %u %.6f\n", index, endStep, read);
    }

    static int run(int, char**) {
        constexpr Plan plans[] = {
            @CONFIGS@
        };
        constexpr unsigned order[][std::size(plans)] = {
            @ORDER@
        };
        static_assert(std::size(order) == gaps*divisions);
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
            CheckedBlock job{*cards.back(), i != 0};
            job.reset(seed);
            job.segment(phase, block, true);
            job.reset(seed);
            std::printf("READY %u %u\n", exponent, plans[i].size);
            job.segment(phase, interval, false);
            job.segment(phase+interval, interval, false);
            job.resources(i);
        }
        std::printf("BASELINE\n");
        CheckedBlock stock{*cards.front(), false};
        stock.reset(seed);
        stock.segment(phase, longInterval, false, longBlock);
        const auto dense = loadValue("residue-2053.bin");
        Products products[std::size(plans)];
        for (unsigned i = 0; i < cards.size(); ++i)
            CheckedBlock{*cards[i], i != 0}.start(dense, i, products[i]);
        for (unsigned round = 0; round < std::size(order); ++round)
            for (unsigned i : order[round])
                CheckedBlock{*cards[i], i != 0}.advance(round, i, products[i], clocks);
        Words unit0, unit1;
        for (unsigned i = 0; i < cards.size(); ++i)
            CheckedBlock{*cards[i], i != 0}.finish(i, products[i], unit0, unit1);
        std::printf("BEGIN_GCD\n");
        const auto start = Clock::now();
        const mpz_class combined = reducedProduct(asInteger(unit0), asInteger(unit1));
        const mpz_class modulus = (mpz_class(1) << exponent) - 1;
        const auto merge = Clock::now();
        mpz_class common;
        mpz_gcd(common.get_mpz_t(), combined.get_mpz_t(), modulus.get_mpz_t());
        if (common != 1) throw std::runtime_error("nonunit left side");
        std::printf("UNITS %.6f %.6f\n", ms(merge-start), ms(Clock::now()-merge));
        return 0;
    }
"""


def _positive(*values):
    if not all(isfinite(v) and v > 0 for v in values):
        raise ValueError("bad stage timing or clock")


def parse(log):
    warm, marker, run = log.partition("BASELINE\n")
    if not marker:
        raise ValueError("missing dense seed run")
    validate_warmups(warm, PLANS)
    expected = ["seed residue", "seed product", "cumulative base-3 identity"] + ["dense seed"]*3
    for i, count in enumerate(ROWS):
        if i:
            expected.append("residue")
        expected.append("geometric identity")
        if i:
            expected.append("product")
        expected.extend(["geometric identity"]*(count-1))
    if [s[5:] for s in run.splitlines() if s.startswith("PASS ")] != expected:
        raise ValueError("incomplete comparisons")
    if not re.search(r"^INTERVAL 2053 ", run, re.M):
        raise ValueError("missing baseline endpoint")

    lines = [s.split() for s in run.splitlines() if s.startswith(
        ("FIRST ", "BLOCK ", "END ", "ROW ", "BEGIN_GCD", "UNITS "))]
    it = iter(lines)
    first = []
    samples = [[] for _ in PLANS]
    checks = [[] for _ in PLANS]
    reads = []
    for i in range(len(PLANS)):
        tag, idx, initial, copy = next(it)
        if (tag, idx) != ("FIRST", str(i)):
            raise ValueError("incorrect first block")
        times = float(initial), float(copy)
        _positive(*times)
        first.append(times)
    for r, order in enumerate(schedule()):
        update = (r+1) % SPLITS == 0 and r+1 < BLOCKS*SPLITS
        for i in order:
            tag, ordinal, idx, duration, products, *clocks = next(it)
            if (tag, int(ordinal), int(idx)) != ("BLOCK", r, i) or len(clocks) != 5:
                raise ValueError("invalid interleave order or clock count")
            squares, extra = float(duration), float(products)
            mhz = list(map(int, clocks))
            _positive(squares, *mhz)
            if update:
                _positive(extra)
            elif extra != 0:
                raise ValueError("unexpected product stage")
            samples[i].append((squares, extra, *mhz))
    for i, rows in enumerate(ROWS):
        for k in range(rows):
            tag, idx, row, compute, download = next(it)
            if (tag, int(idx), int(row)) != ("ROW", i, k):
                raise ValueError("missing geometric row")
            times = float(compute), float(download)
            _positive(*times)
            checks[i].append(times)
        tag, idx, step, read = next(it)
        if (tag, int(idx), int(step)) != ("END", i, END):
            raise ValueError("incorrect terminal step")
        _positive(float(read))
        reads.append(float(read))
    if next(it) != ["BEGIN_GCD"]:
        raise ValueError("missing unit check")
    tag, merge, gcd = next(it)
    if tag != "UNITS" or next(it, None) is not None:
        raise ValueError("invalid unit check")
    cpu = float(merge), float(gcd)
    _positive(*cpu)
    return first, samples, checks, reads, cpu


def projected_spans(first, samples, checks, reads, cpu):
    """Price the same 1,056 spacing over the power-10 proof spans of this exponent."""
    from mersenne_native_checked import CANDIDATE
    from mersenne_proof_power import proof_points

    lengths = proof_points(CANDIDATE, 10)
    gaps = [(b-a-1)//SPACING for a, b in zip([0]+lengths[:-1], lengths)]
    if set(gaps) != {378} or FIRST + 2*max(gaps) > SPACING:
        raise ValueError("different endpoint schedule requires a fresh price")
    span = CANDIDATE / len(lengths)
    initial = span - SPACING*gaps[0]
    prices = []
    for i, data in enumerate(samples):
        main = mean(row[0] for row in data) / CHUNK
        update = mean(row[1] for row in data if row[1])
        fixed = first[i][1] + reads[i] + sum(sum(row) for row in checks[i])
        total = first[i][0]*(initial/FIRST) + fixed + main*(span-initial) + update*(gaps[0]-1)
        prices.append(total)
    print("projected s/span before GMP", *(f"{n/1000:.4f}" for n in prices))
    print(f"11M layout saving {1-prices[1]/prices[0]:.4%}, geometric 10M vs separate 11M "
          f"{1-prices[2]/prices[1]:.4%}, margin {(prices[1]-prices[2])/1000:.4f} s/span")
    merge, gcd = cpu
    fold = merge*1023/1024
    for label, base, extra in (("10M only", 0, merge+gcd), ("both serial", gcd, merge+gcd),
                               ("batched estimate", fold+gcd/1024, merge+fold+gcd/1024)):
        print(f"unit checks {label}, 10M saving {1-(prices[2]+extra)/(prices[1]+base):.4%}")
    print("3 lanes vs 11M without GCD, spans/batch, extra seconds/span, saving, "
          "break-even mean steps per latent fault")
    for size in (2, 3, 4, 8, 16, 32, 64, 1024):
        # Copy the first three left sides, merge each subsequent triple
        # lane by lane, then use two protected products before the GCD.
        groups = (len(lengths)+size-1)//size
        cost = ((3*len(lengths)-groups)*merge + groups*gcd)/len(lengths)
        ratio = (prices[2]+cost)/prices[1]
        spacing = size*span/(-log(ratio)) if ratio < 1 else float("inf")
        print(size, f"{cost/1000:.4f}", f"{1-ratio:.4%}", f"{spacing:.0f}")
    return prices


def verify_geometric(report):
    trial, = report["trials"]
    if trial["mode"] != "geometric" or report["long_hashes"] != LONG_HASHES:
        raise ValueError("missing experiment or mismatch at step 2053")
    hashes = report["geometric_hashes"]
    if (set(hashes) != {"residue", "product", "row1", "row2"} or len(set(hashes.values())) != 4
            or not all(re.fullmatch("[0-9a-f]{64}", digest) for digest in hashes.values())):
        raise ValueError("missing new register digests")
    first, samples, checks, reads, cpu = parse(trial["log"])
    print("PASS short GMP registers, step 2053, three terminal and product pairs, five checks and GCD")
    print("plan, main ms/step, update ms, verify ms, reads ms, MHz, measured active ms/step before CPU merge")
    for i, data in enumerate(samples):
        main = mean(row[0] for row in data) / CHUNK
        extra = mean(row[1] for row in data if row[1])
        verify = sum(row[0] for row in checks[i])
        read = reads[i] + sum(row[1] for row in checks[i])
        sm = mean(x for row in data for x in row[2:6])
        active = sum(first[i]) + sum(row[0]+row[1] for row in data) + verify + read
        print(i, *(f"{n:.6f}" for n in (main, extra, verify, read, sm, active/(END-2053))))
    print("GMP merge and GCD ms", *cpu)
    for base, candidate in ((0, 1), (1, 2)):
        left, right = samples[base], samples[candidate]
        savings = []
        for start in range(0, len(left), SPLITS):
            x = sum(row[0] for row in left[start:start+SPLITS])
            y = sum(row[0] for row in right[start:start+SPLITS])
            savings.append(1-y/x)
        print(f"{candidate} vs {base} main saving {1-sum(row[0] for row in right)/sum(row[0] for row in left):.4%}",
              "per block", *(f"{value:.3%}" for value in savings))
    projected_spans(first, samples, checks, reads, cpu)
    return first, samples, checks, reads, cpu
