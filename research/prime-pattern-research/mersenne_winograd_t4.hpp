    // After the checked run, isolate one kernel at a time on fixed inputs.
    // Prepare the real scratch image once per direction, outside all timings.
    static void isolated(std::vector<std::unique_ptr<Gpu>>& cards, Clocks& clocks,
                         const unsigned (&order)[gaps*divisions][2]) {
        constexpr unsigned repeats = @REPEATS@;
        for (unsigned inverse : {0u, 1u}) {
            for (auto& card : cards) {
                auto& g = *card;
                g.fftP(g.buf1, g.bufData);
                if (inverse) {
                    g.fftMidIn(g.buf1);
                    g.tailSquare(g.buf1);
                    g.replay();
                }
                g.queue.finish();
                auto& kernel = inverse ? g.kfftMidOutGF61 : g.kfftMidInGF61;
                kernel.setQueue(&g.queue);
                kernel(g.buf1, g.buf3, 0);
                g.queue.finish();
            }
            for (unsigned j = 0; j < std::size(order); ++j) {
                for (unsigned i : order[j]) {
                    auto& g = *cards[i];
                    auto& kernel = inverse ? g.kfftMidOutGF61 : g.kfftMidInGF61;
                    const unsigned before = clocks.mhz(1);
                    const auto start = Clock::now();
                    for (unsigned k = 0; k < repeats; ++k) kernel(g.buf1, g.buf3, 0);
                    g.queue.finish();
                    const auto elapsed = ms(Clock::now()-start);
                    std::printf("ISOLATED %u %u %u %u %.6f %u %u %u\n", inverse, j, i, repeats,
                                elapsed, before, clocks.mhz(1), clocks.mhz(2));
                }
            }
        }
    }
