    // Keep products on the three-pass path. The orbit only replaces the
    // M61 part of a square. Entry and exit use the native exterior layout.
    struct Orbit {
        Gpu& card;
        Kernel pair, carry;
        Orbit(Gpu& g, unsigned shift) :
            card(g),
            pair("orbitSquareGF61", &g.compiler, g.profile.make("orbitSquareGF61"),
                 &g.queue, "tailsquare.cl", "orbitSquareGF61", g.hN/16,
                 g.kernelDefines(Gpu::K61) + " -DORBIT_TEST=1 -DORBIT_SHIFT=" + std::to_string(shift)),
            carry("orbitCarry", &g.compiler, g.profile.make("orbitCarry"),
                  &g.queue, "carryfused.cl", "carryFused", g.WIDTH*(g.BIG_H + 2)/8,
                  g.kernelDefines(Gpu::KALL) + " -DORBIT_CARRY=1 -DORBIT_SHIFT=" + std::to_string(shift)) {
            pair.setFixedArgs(3, g.bufTrigH, g.bufTrigM);
            carry.setFixedArgs(3, g.bufCarry, g.bufReady, g.bufTrigW, g.bufStatsCarry, g.bufWeights);
        }

        void step(bool first, bool last) {
            auto& g = card;
            if (first) g.fftP(g.buf1, g.bufData);
            g.kfftMidInGF31(g.buf1, g.buf3, 0u);
            g.ktailSquareGF31(g.buf3, g.buf1, 0u);
            g.kfftMidOutGF31(g.buf1, g.buf3, 0u);
            const unsigned layout = (first ? 0u : 1u) + (last ? 0u : 2u);
            pair(g.buf1, g.buf3, layout);
            if (last) {
                g.fftW(g.buf3, g.buf1);
                g.carryA(g.bufData, g.buf3);
                g.carryB(g.bufData);
            } else {
                carry(g.buf3, g.buf1, g.updateCarryPos(1));
            }
        }
    };

    void chain(const Targets& ref, Orbit* orbit, unsigned visit, unsigned round,
               unsigned tile, bool warm) {
        auto step = [&](bool first, bool last) {
            if (orbit) orbit->step(first, last);
            else gpu.square(gpu.bufData, gpu.bufData,
                            first ? Gpu::LEAD_NONE : Gpu::LEAD_WIDTH,
                            last ? Gpu::LEAD_NONE : Gpu::LEAD_WIDTH);
        };
        gpu.writeIn(gpu.bufData, warm ? ref.at27 : ref.product);
        gpu.queue.finish();
        auto start = Clock::now();
        step(true, false);
        gpu.queue.finish();
        auto entered = Clock::now();
        for (unsigned i = 0; i < (warm ? 1u : 12u); ++i) step(false, false);
        gpu.queue.finish();
        auto middle = Clock::now();
        step(false, true);
        gpu.queue.finish();
        auto stop = Clock::now();
        expect(gpu.readData(), warm ? ref.dense : ref.held, warm ? "GMP orbit warm" : "GMP orbit chain");
        if (!warm) {
            std::printf("ORBIT %u %u %u %.6f %.6f %.6f\n", visit, round, tile,
                        ms(entered-start), ms(middle-entered), ms(stop-middle));
            std::this_thread::sleep_for(std::chrono::milliseconds(240));
        }
    }

    static int run(int argc, char** argv) {
        if (argc == 2 && std::string_view(argv[1]) == "prepare") {
            prepare();
            return 0;
        }
        const bool timed = argc == 2 && std::string_view(argv[1]) == "time";
        Args args;
        args.proofResultDir = args.proofToVerifyDir = args.cacheDir = ".";
        args.setDefaults();
        Context context(getDevice(args.device));
        Background background;
        Targets targets(true);
        for (unsigned visit = 0; visit < 3; ++visit) {
            if (!timed && visit != 1) continue;
            const char* name = visit == 1 ? "1:2K:5:512:101" : "1:1K:10:512:101";
            const FFTConfig fft{name};
            if (fft.spec() != name || fft.size() != (10u << 20) || !fft.isPfa() ||
                fft.shape.fft_type != FFT3161 || exponent > fft.maxExp())
                throw std::runtime_error("unexpected transform");
            TrigBufCache cache(&context);
            GpuCommon shared{&context, &args, &cache, &background};
            std::vector<KeyVal> flags{{"WMUL","2"}, {"INPLACE","0"}, {"MULTI_Q","0"},
                {"TAIL_KERNELS","0"}, {"TAIL_TRIGS31","0"}, {"TAIL_TRIGS61","0"},
                {"PAD","0"}, {"OUT_WG","128"}, {"OUT_SIZEX","16"}};
            std::printf("VISIT %u %s\n", visit, name);
            auto card = Gpu::make(exponent, shared, fft, flags);
            if (!card->tail_single_wide || !card->tail_single_kernel || card->useLongCarry ||
                card->in_place || card->multi_q || card->wmul != 2 || card->msplit ||
                card->nW != 8 || card->nH != 8 || card->statsBits || card->wantROE)
                throw std::runtime_error("unexpected effective transform");
            CheckedBlock block{*card, false};
            block.trial(visit, 10, targets, 0);
            if (visit != 1) {
                for (unsigned i = 0; i < 3; ++i) block.chain(targets, nullptr, visit, i, 0, false);
                continue;
            }
            Orbit small(*card, 2);
            Orbit large(*card, 5);
            block.chain(targets, &small, visit, 0, 4, true);
            block.chain(targets, &large, visit, 0, 32, true);
            constexpr unsigned order[][3] = {
                {0,4,32}, {4,32,0}, {32,0,4}, {32,4,0}, {0,32,4}, {4,0,32}
            };
            for (unsigned i = 0; i < (timed ? std::size(order) : 1u); ++i) {
                for (unsigned tile : order[i]) {
                    Orbit* plan = tile == 0 ? nullptr : tile == 4 ? &small : &large;
                    block.chain(targets, plan, visit, i, tile, false);
                }
            }
        }
        return 0;
    }
