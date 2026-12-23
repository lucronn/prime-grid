// Six registers suffice. One spare holds the captured spectrum until the
// bucket multiplication consumes it. The next carry pass then reuses it.
cl_kernel capture_kernel = nullptr;

void accumulate_powers(const std::vector<unsigned>& digits, size_t *regs) {
    if (_reg_count != 6 || _n != (1u << 24) || _reg_segmented || digits.empty())
        throw std::invalid_argument("unexpected capture configuration");
    if (!join_kernel) join_kernel = prepare_custom("join64");
    if (!capture_kernel) capture_kernel = create_kernel_transform("square_capture");
    unsigned occurrences[5] = {}, remaining[5] = {};
    for (unsigned index : digits) {
        if (index > 4) throw std::invalid_argument("unknown bucket");
        ++occurrences[index];
        ++remaining[index];
    }
    // R0 is the input. R1..4 correspond to the four digit values.
    for (unsigned r = 0; r <= 5; ++r) regs[r] = r;
    size_t& active = regs[0];
    size_t& spare = regs[5];
    std::vector<uint64> unity;
    for (unsigned b = 1; b <= 4; ++b) {
        if (occurrences[b] >= 2) continue;
        // A device fill followed by a one-word write left stale words on M4.
        // Use the full upload path for an empty or single-use bucket.
        if (unity.empty()) {
            unity.resize(_n);
            unity[0] = mod_invert(_n / 2);
        }
        write_reg(unity.data(), b);
        if (occurrences[b]) forward64_0(b);
    }
    const auto finish = [&](size_t& reg, bool last) {
        backward256(reg, 4096, 9);
        if (last) {
            backward64_0(reg);
            carry_weight_mul(reg, 1);
        } else {
            const size_t groups = (_n / 128 + 13) / 14;
            apply_custom(join_kernel, reg, spare, groups * 256, 256);
            std::swap(reg, spare);
        }
    };
    using Clock = std::chrono::steady_clock;
    finish_all_queues();
    auto start = Clock::now();
    unsigned taps = 0;
    forward64_0(active);
    for (size_t j = 0; j < digits.size(); ++j) {
        const unsigned b = digits[j];
        const bool first_copy = b && remaining[b] >= 2 && remaining[b] == occurrences[b];
        if (first_copy) copy(regs[b], active);
        forward256(active, 4096, 9);
        if (b && !first_copy) {
            ek_mul(capture_kernel, 8, active, spare, 256);
            forward256(regs[b], 4096, 9);
            mul1024(regs[b], spare);
            finish(regs[b], remaining[b] == 1);
            ++taps;
        } else {
            sqr1024(active);
        }
        --remaining[b];
        finish(active, j + 1 == digits.size());
        if ((j+1) % 8 == 0 || j+1 == digits.size()) {
            finish_all_queues();
            const auto duration = Clock::now() - start;
            const double ms = std::chrono::duration<double,std::milli>(duration).count();
            std::printf("STREAM %zu %u %.5f\n", j + 1, taps, ms);
            std::this_thread::sleep_for(3 * duration);
            start = Clock::now();
            taps = 0;
        }
    }
}
