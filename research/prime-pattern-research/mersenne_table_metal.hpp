    // Compute the held-out endpoint in a process with no Metal context.
    static void prepare() {
        if (!fs::exists("seed-30.bin") || !fs::exists("multiply-30.bin")) {
            Reference fresh;
        }
        mpz_class x = asInteger(loadValue("multiply-30.bin"));
        for (unsigned step = 0; step < 14; ++step) x = reducedProduct(x, x);
        auto held = canonical(x);
        saveValue("held-14.bin", held);
        std::puts("PASS GMP reference 14");
    }

    struct Targets {
        Words at27, dense, product;
        Words at32, at38, held;
        explicit Targets(bool paired) {
            if (paired) {
                at27 = power3(1u << 27);
                dense = loadValue("seed-30.bin");
                product = loadValue("multiply-30.bin");
                held = loadValue("held-14.bin");
                return;
            }
            Reference ref;
            at27 = std::move(ref.at27);
            dense = std::move(ref.dense);
            product = std::move(ref.product);
            mpz_class x = asInteger(dense);
            for (unsigned step = 1; step <= 8; ++step) {
                x = reducedProduct(x, x);
                if (step == 2) at32 = canonical(x);
            }
            at38 = canonical(x);
        }
    };

    void tableControl() {
        // A width transform of two equivalent signed encodings must coincide
        // after recoding. With no recoding, their individual weighted digits
        // differ. The third input changes the residue by one.
        auto width = [&](Word low, Word last) {
            std::vector<Word> words(gpu.N);
            words.front() = low;
            words.back() = last;
            gpu.bufData.write(words);
            gpu.fftP(gpu.buf1, gpu.bufData);
            return gpu.buf3.read();
        };
        auto same = [](const auto& x, const auto& y) {
            return x.size() == y.size() && !std::memcmp(x.data(), y.data(), x.size()*sizeof(double));
        };
        const Word half = Word(1) << 36;
        gpu.buf3.zero();
        {
            auto baseline = width(0, -half);
            if (!same(baseline, width(-1, half)) || same(baseline, width(0, half)))
                throw std::runtime_error("entrance did not resolve signed wrap");
        }

        // The squared low value straddles half of 2^38. The two threshold
        // choices differ from ordinary balancing on one side of that half.
        // Compare transformed buffers before any reduction to the same integer.
        for (u64 value : {370726u, 370730u}) {
            Words raw(wordCount);
            raw[0] = u32(value);
            gpu.writeIn(gpu.bufData, raw);
            gpu.square(gpu.bufData, gpu.bufData, Gpu::LEAD_NONE, Gpu::LEAD_WIDTH);
            const auto fused = gpu.buf3.read();
            raw[0] = u32(value*value);
            raw[1] = u32(value*value >> 32);
            gpu.writeIn(gpu.bufData, raw);
            gpu.fftP(gpu.buf1, gpu.bufData);
            if (!same(fused, gpu.buf3.read()))
                throw std::runtime_error("fused square differs from fresh entrance");
        }
        std::puts("PASS width wrap, differing input and both sides of half");
    }

    void trial(unsigned visit, unsigned size, const Targets& ref, unsigned trials) {
        if (size == 10) tableControl();
        gpu.writeIn(gpu.bufData, ref.at27);
        squares(gpu.bufData, 3);
        expect(gpu.readData(), ref.dense, "GMP step 30");
        gpu.writeIn(gpu.bufCheck, ref.at27);
        gpu.modMul(gpu.bufCheck, gpu.bufData);
        expect(gpu.readCheck(), ref.product, "GMP unequal product");

        for (unsigned index = 0; index < trials; ++index) {
            for (unsigned order : {0u, 1u}) {
                const unsigned count = (index + order + visit) % 2 ? 2 : 8;
                gpu.writeIn(gpu.bufData, ref.dense);
                gpu.queue.finish();
                const auto start = Clock::now();
                squares(gpu.bufData, count);
                const double elapsed = ms(Clock::now()-start);
                expect(gpu.readData(), count == 2 ? ref.at32 : ref.at38, "GMP chain");
                std::printf("CHAIN %u %u %u %u %.6f\n", visit, size, index, count, elapsed);
                std::this_thread::sleep_for(std::chrono::milliseconds(240));
            }
            gpu.writeIn(gpu.bufData, ref.dense);
            gpu.writeIn(gpu.bufCheck, ref.at27);
            gpu.queue.finish();
            const auto start = Clock::now();
            gpu.modMul(gpu.bufCheck, gpu.bufData);
            gpu.queue.finish();
            const double elapsed = ms(Clock::now()-start);
            expect(gpu.readCheck(), ref.product, "GMP product");
            expect(gpu.readData(), ref.dense, "preserved operand");
            std::printf("PRODUCT %u %u %u %.6f\n", visit, size, index, elapsed);
        }
    }

    void steady(unsigned pair, unsigned size, const Targets& targets) {
        auto& state = gpu.bufData;
        gpu.writeIn(state, targets.product);
        gpu.queue.finish();
        auto start = Clock::now();
        gpu.square(state, state, Gpu::LEAD_NONE, Gpu::LEAD_WIDTH);
        gpu.queue.finish();
        const auto entered = Clock::now();
        for (unsigned i = 0; i < 12; ++i)
            gpu.square(state, state, Gpu::LEAD_WIDTH, Gpu::LEAD_WIDTH);
        gpu.queue.finish();
        const auto finished = Clock::now();
        gpu.square(state, state, Gpu::LEAD_WIDTH, Gpu::LEAD_NONE);
        gpu.queue.finish();
        const auto exited = Clock::now();
        expect(gpu.readData(), targets.held, "GMP held product");
        std::printf("STEADY %u %u %.6f %.6f %.6f\n", pair, size,
                    ms(entered-start), ms(finished-entered), ms(exited-finished));
        std::this_thread::sleep_for(std::chrono::milliseconds(320));
    }

    static int run(int argc, char** argv) {
        if (argc == 2 && std::string_view(argv[1]) == "prepare") {
            prepare();
            return 0;
        }
        if (argc < 3 || argc > 8) throw std::invalid_argument("expected trials and plan order");
        const bool paired = std::string_view(argv[1]) == "steady";
        if (paired && argc != 4) throw std::invalid_argument("expected two plans");
        const unsigned trials = paired ? 0 : std::stoul(argv[1]);
        if (trials > 3) throw std::invalid_argument("at most three trials per visit");
        Args args;
        args.proofResultDir = args.proofToVerifyDir = args.cacheDir = ".";
        args.setDefaults();
        Context context(getDevice(args.device));
        Background background;
        Targets targets(paired);
        constexpr unsigned leads[] = {0, 1, 1, 0, 1, 0, 0, 1};
        const unsigned visits = paired ? 2 * std::size(leads) : argc - 2;
        for (unsigned visit = 0; visit < visits; ++visit) {
            const unsigned pair = visit / 2;
            const unsigned i = 2 + (paired ? (leads[pair] ^ (visit % 2)) : visit);
            const FFTConfig fft{argv[i]};
            const unsigned size = fft.size() >> 20;
            const bool hybrid = size == 8;
            if (fft.spec() != argv[i] || (size != 8 && size != 10 && size != 11) ||
                fft.isPfa() == hybrid || fft.shape.fft_type != (hybrid ? FFT323161 : FFT3161) ||
                exponent > fft.maxExp())
                throw std::runtime_error("unexpected trial plan");
            std::vector<KeyVal> flags{{"WMUL", "2"}, {"INPLACE", "0"}, {"MULTI_Q", "0"},
                                      {"TAIL_KERNELS", size == 10 ? "0" : "2"}};
            if (size == 10) flags.emplace_back("TAIL_TRIGS31", "0");
            if (hybrid) {
                flags.emplace_back("TABMUL_CHAIN32", "1");
                flags.emplace_back("TAIL_TRIGS32", "0");
            }
            // Release both the card and its strong trig cache before the next visit.
            TrigBufCache cache(&context);
            GpuCommon shared{&context, &args, &cache, &background};
            std::printf("PLAN %u %u %s %llu\n", visit, size, argv[i], (unsigned long long)fft.maxExp());
            auto card = Gpu::make(exponent, shared, fft, flags);
            if (card->tail_single_wide != (size == 10) || !card->tail_single_kernel ||
                card->useLongCarry || card->in_place || card->multi_q || card->wmul != 2 ||
                card->nW != 8 || card->nH != 8 || card->statsBits || card->wantROE)
                throw std::runtime_error("unexpected effective Metal configuration");
            CheckedBlock block{*card, false};
            block.trial(visit, size, targets, trials);
            if (paired) block.steady(pair, size, targets);
        }
        return 0;
    }
