void timePlan(Gpu& gpu) {
    static_assert(phase >= 29 && phase == origin);
    CheckedBlock worker{gpu, ".", false};
    Words seed(wordCount, 0);
    seed[0] = 3;
    gpu.writeIn(gpu.bufData, seed);
    expect(gpu.readData(), seed, "seed");
    unsigned previous = 0;
    for (unsigned i : {27u, 28u, phase}) {
        worker.squares(gpu.bufData, i - previous);
        auto x = gpu.readData();
        validate(x);
        if (i == phase) {
            // The initial Gerbicz product consists only of X_phase.
            gpu.writeIn(gpu.bufCheck, x);
            expect(gpu.readCheck(), x, "initial product");
            auto d = x;
            saveValue(worker.file(i, true), d);
        }
        saveValue(worker.file(i, false), x);
        previous = i;
    }
    worker.segment(origin, origin + 2 * block, false);
    worker.restore(origin);
    for (unsigned start : {origin, origin + interval}) {
        const auto begin = Clock::now();
        worker.segment(start, start + interval, false);
        const auto elapsed = std::chrono::duration<double>(Clock::now() - begin);
        std::printf("SECONDS %u %.9f\n", start + interval, elapsed.count());
    }
}
