    static constexpr unsigned visitGaps = 6;
    static_assert(gaps == 48 && endStep == 49310);

    void initialize(unsigned index, const Words& seed, Products& products) {
        const unsigned count = index ? 4 : 1;
        products.reserve(count);
        for (unsigned k = 0; k < count; ++k)
            products.emplace_back(nullptr, &gpu.queue, gpu.bufData.size);
        gpu.queue.finish();
        const auto begin = Clock::now();
        gpu.writeIn(gpu.bufData, seed);
        gpu.queue.finish();
        expect(gpu.readData(), seed, "dense seed");
        gpu.bufStage << gpu.bufData;
        gpu.queue.finish();
        const auto start = Clock::now();
        squares(gpu.bufData, first);
        const auto copy = Clock::now();
        products[0] << gpu.bufData;
        if (index) {
            products[1] << gpu.bufData;
            products[2] << gpu.bufData;
        }
        gpu.queue.finish();
        std::printf("FIRST %u %.6f %.6f %.6f\n", index, ms(start-begin), ms(copy-start),
                    ms(Clock::now()-copy));
    }

    void visit(unsigned pair, unsigned index, Products& products, Clocks& clocks) {
        const auto start = Clock::now();
        for (unsigned gap = pair*visitGaps; gap < (pair+1)*visitGaps; ++gap) {
            unsigned readings[8];
            auto lead = Gpu::LEAD_NONE;
            const auto begin = Clock::now();
            for (unsigned step = 1; step <= spacing; ++step) {
                auto next = step == spacing ? Gpu::LEAD_NONE : Gpu::LEAD_WIDTH;
                gpu.square(gpu.bufData, gpu.bufData, lead, next);
                lead = next;
                if (step % 128 == 0) {
                    gpu.queue.finish();
                    readings[step/128-1] = clocks.mhz(1);
                }
            }
            const auto stop = Clock::now();
            // Retain the earlier trial's terminal until all timed visits finish.
            if (gap+1 == visitGaps) gpu.bufCheck << gpu.bufData;
            if (gap+1 < gaps) {
                gpu.modMul(products[0], gpu.bufData);
                if (index) {
                    for (unsigned k = 1; k <= 2; ++k) {
                        squares(products[k], k);
                        gpu.modMul(products[k], gpu.bufData);
                    }
                }
                gpu.queue.finish();
            }
            const double update = gap+1 < gaps ? ms(Clock::now()-stop) : 0;
            std::printf("BLOCK %u %u %.6f %.6f", gap, index, ms(stop-begin), update);
            for (auto value : readings) std::printf(" %u", value);
            std::printf(" %u\n", clocks.mhz(2));
        }
        std::printf("VISIT %u %u %.6f\n", pair, index, ms(Clock::now()-start));
    }

    Words snapshot(unsigned index, Products& products) {
        const auto start = Clock::now();
        auto terminal = gpu.readData();
        validate(terminal);
        const auto read = ms(Clock::now()-start);
        auto saved = terminal;
        endpoint(endStep, "residue", saved);
        auto at6302 = gpu.readCheck();
        validate(at6302);
        endpoint(initial + first + visitGaps*spacing, "residue", at6302);
        auto acc = gpu.readAndCompress(products[0]);
        validate(acc);
        endpoint(endStep, "acc0", acc);
        std::printf("END %u %u %.6f\n", index, endStep, read);
        return terminal;
    }

@DIRECT_METHODS@
    static int run(int, char**) {
        constexpr Plan plans[] = {
            @CONFIGS@
        };
        constexpr unsigned leads[] = {@LEADS@};
        static_assert(std::size(plans) == 2 && std::size(leads)*visitGaps == gaps);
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
        Reference ref;
        for (unsigned i = 0; i < std::size(plans); ++i) {
            std::printf("WARM %u\n", i);
            cards.push_back(prepare(plans[i], shared));
            CheckedBlock{*cards.back(), i != 0}.warm(i, ref);
        }
        std::printf("CROSSOVER %u %u %u %u %u\n", exponent, initial, first, spacing, gaps);
        Products products[2];
        Words terminal[2];
        for (unsigned i = 0; i < 2; ++i)
            CheckedBlock{*cards[i], i != 0}.initialize(i, ref.dense, products[i]);
        for (unsigned pair = 0; pair < std::size(leads); ++pair)
            for (unsigned i : {leads[pair], 1u-leads[pair]})
                CheckedBlock{*cards[i], i != 0}.visit(pair, i, products[i], clocks);
        for (unsigned i = 0; i < 2; ++i)
            terminal[i] = CheckedBlock{*cards[i], i != 0}.snapshot(i, products[i]);
        CheckedBlock{*cards[1], true}.verifyRow(1, 0, products[1], terminal[1]);
        CheckedBlock{*cards[0], false}.verifyRow(0, 3, products[0], terminal[0]);
        for (unsigned k : {1u, 2u})
            CheckedBlock{*cards[1], true}.verifyRow(1, k, products[1], terminal[1]);
        return 0;
    }
