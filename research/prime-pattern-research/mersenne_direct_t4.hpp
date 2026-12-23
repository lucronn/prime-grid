    using Products = std::vector<Buffer<Word>>;
    static constexpr unsigned initial = 30, first = 128, spacing = 1024, gaps = 6;
    static constexpr unsigned chunk = 256, divisions = spacing/chunk;
    static constexpr unsigned endStep = initial + first + gaps*spacing;
    static_assert(exponent == 389151821 && endStep == 6302 && first + 2*gaps <= spacing);

    static Words canonical(const mpz_class& x) {
        if (x <= 0 || mpz_sizeinbase(x.get_mpz_t(), 2) > exponent)
            throw std::runtime_error("invalid GMP reference");
        Words out(wordCount);
        mpz_export(out.data(), nullptr, -1, sizeof(u32), 0, 0, x.get_mpz_t());
        validate(out);
        if (asInteger(out) != x) throw std::runtime_error("reference round trip");
        return out;
    }

    struct Reference {
        Words at27, dense, product;
        Reference() {
            const auto start = Clock::now();
            at27 = power3(1u << 27);
            const auto a = asInteger(at27);
            mpz_class x = a;
            for (unsigned step = 28; step <= initial; ++step) x = reducedProduct(x, x);
            dense = canonical(x);
            product = canonical(reducedProduct(x, a));
            std::printf("GMP %u 27 %u %.6f\n", exponent, initial, ms(Clock::now()-start));
            auto saved = dense;
            saveValue("seed-30.bin", saved);
            saved = product;
            saveValue("multiply-30.bin", saved);
        }
    };

    void warm(unsigned index, const Reference& ref) {
        reset(power3(1u << phase));
        squares(gpu.bufData, 27-phase);
        expect(gpu.readData(), ref.at27, "GMP step 27");
        gpu.bufCheck << gpu.bufData;
        squares(gpu.bufData, initial-27);
        gpu.modMul(gpu.bufCheck, gpu.bufData);
        gpu.queue.finish();
        expect(gpu.readData(), ref.dense, "GMP step 30");
        expect(gpu.readCheck(), ref.product, "GMP unequal product");
        resources(index);
    }

    void start(unsigned index, const Words& seed, Products& products) {
        gpu.writeIn(gpu.bufData, seed);
        gpu.queue.finish();
        expect(gpu.readData(), seed, "dense seed");
        gpu.bufStage << gpu.bufData;
        // Three independent accumulators and a scratch register for one clean power.
        products.reserve(4);
        for (unsigned k = 0; k < 4; ++k)
            products.emplace_back(nullptr, &gpu.queue, gpu.bufData.size);
        gpu.queue.finish();
        const auto begin = Clock::now();
        squares(gpu.bufData, first);
        const auto copy = Clock::now();
        products[0] << gpu.bufData;
        gpu.queue.finish();
        const auto extra = Clock::now();
        products[1] << gpu.bufData;
        products[2] << gpu.bufData;
        gpu.queue.finish();
        std::printf("FIRST %u %.6f %.6f %.6f\n", index, ms(copy-begin), ms(extra-copy),
                    ms(Clock::now()-extra));
    }

    void advance(unsigned round, unsigned index, Products& products, Clocks& clocks) {
        const unsigned part = round % divisions;
        const bool materialize = part + 1 == divisions;
        auto lead = part ? Gpu::LEAD_WIDTH : Gpu::LEAD_NONE;
        unsigned readings[4];
        const auto begin = Clock::now();
        for (unsigned step = 1; step <= chunk; ++step) {
            auto next = materialize && step == chunk ? Gpu::LEAD_NONE : Gpu::LEAD_WIDTH;
            gpu.square(gpu.bufData, gpu.bufData, lead, next);
            lead = next;
            if (step % 64 == 0) {
                gpu.queue.finish();
                readings[step/64-1] = clocks.mhz(1);
            }
        }
        const auto stop = Clock::now();
        double single = 0, additional = 0;
        if (materialize && round+1 < gaps*divisions) {
            gpu.modMul(products[0], gpu.bufData);
            gpu.queue.finish();
            const auto more = Clock::now();
            for (unsigned k = 1; k <= 2; ++k) {
                squares(products[k], k);
                gpu.modMul(products[k], gpu.bufData);
            }
            gpu.queue.finish();
            single = ms(more-stop);
            additional = ms(Clock::now()-more);
        }
        std::printf("BLOCK %u %u %.6f %.6f %.6f %u %u %u %u %u\n", round, index,
                    ms(stop-begin), single, additional, readings[0], readings[1],
                    readings[2], readings[3], clocks.mhz(2));
    }

    Words snapshot(unsigned index, Products& products) {
        const auto start = Clock::now();
        auto terminal = gpu.readData();
        validate(terminal);
        const auto read = ms(Clock::now()-start);
        // File output and independent agreement of the three J_k are diagnostic costs.
        auto saved = terminal;
        endpoint(endStep, "residue", saved);
        for (unsigned k = 0; k < 3; ++k) {
            auto acc = gpu.readAndCompress(products[k]);
            validate(acc);
            endpoint(endStep, ("acc" + std::to_string(k)).c_str(), acc);
        }
        std::printf("END %u %u %.6f\n", index, endStep, read);
        return terminal;
    }

    void direct(Buffer<Word>& acc, Buffer<Word>& cache, unsigned k) {
        auto& work = gpu.bufCheck;
        const unsigned width = k ? 341 : 512;
        const unsigned shift = first + k*gaps;
        if (k > 1 || (spacing-k)%width || shift >= spacing-width)
            throw std::runtime_error("unsupported direct chain");
        // R_m = acc^(2^m-1). Build a clean R_width independently for this row.
        work << acc;
        unsigned size = 1;
        for (unsigned bit = std::bit_floor(width) >> 1; bit; bit >>= 1) {
            cache << work;
            squares(work, size);
            gpu.modMul(work, cache);
            size *= 2;
            if (width & bit) {
                squares(work, 1);
                gpu.modMul(work, acc);
                ++size;
            }
        }
        if (size != width) throw std::runtime_error("incorrect clean power");
        cache << work;
        unsigned left = spacing-width;
        while (left > k) {
            const unsigned after = left-width;
            if (after <= shift && shift < left) {
                squares(work, left-shift);
                gpu.modMul(work, gpu.bufStage);
                left = shift;
            }
            squares(work, left-after);
            gpu.modMul(work, cache);
            left = after;
        }
        squares(work, k);
    }

    void verifyRow(unsigned index, unsigned row, Products& products, const Words& terminal) {
        // First two direct rows keep J_0 intact for the final ordinary control.
        const auto k = row == 3 ? 0u : row;
        auto& acc = products[k];
        const auto begin = Clock::now();
        if (row < 2) {
            direct(acc, products[3], k);
        } else {
            auto& right = gpu.bufCheck;
            right << acc;
            if (k) squares(acc, k);
            gpu.modMul(acc, gpu.bufData);
            const auto shift = first + k*gaps;
            squares(right, spacing-shift);
            gpu.modMul(right, gpu.bufStage);
            squares(right, shift);
        }
        const auto download = Clock::now();
        auto right = gpu.readCheck();
        validate(right);
        if (row < 2) {
            expect(right, terminal, "direct identity");
        } else {
            expect(right, gpu.readAndCompress(acc), "ordinary identity");
        }
        std::printf("ROW %u %u %.6f %.6f\n", index, row, ms(download-begin),
                    ms(Clock::now()-download));
    }

    static int run(int, char**) {
        constexpr Plan plans[] = {
            @CONFIGS@
        };
        constexpr unsigned order[][std::size(plans)] = {
            @ORDER@
        };
        constexpr unsigned checks[][std::size(plans)] = {
            @CHECKS@
        };
        static_assert(std::size(order) == gaps*divisions && std::size(checks) == 4);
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
        std::printf("DIRECT %u %u %u %u\n", exponent, initial, first, spacing);
        Products products[std::size(plans)];
        Words endpoints[std::size(plans)];
        for (unsigned i = 0; i < cards.size(); ++i)
            CheckedBlock{*cards[i], i != 0}.start(i, ref.dense, products[i]);
        for (unsigned round = 0; round < std::size(order); ++round)
            for (unsigned i : order[round])
                CheckedBlock{*cards[i], i != 0}.advance(round, i, products[i], clocks);
        for (unsigned i = 0; i < cards.size(); ++i)
            endpoints[i] = CheckedBlock{*cards[i], i != 0}.snapshot(i, products[i]);
        for (unsigned row = 0; row < std::size(checks); ++row)
            for (unsigned i : checks[row])
                CheckedBlock{*cards[i], i != 0}.verifyRow(i, row, products[i], endpoints[i]);
        return 0;
    }
