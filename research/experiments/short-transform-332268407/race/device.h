// Methods of the isolated gpu benchmark subclass build. Four flat device
// registers are shared by the reference, alternate and scratch paths.
cl_kernel join_kernel = nullptr;
cl_kernel unpack_kernel = nullptr;
cl_kernel pack_kernel = nullptr;
#ifdef MARIN_CENTER
cl_kernel paired_kernel = nullptr, private_kernel = nullptr;
#endif
#ifdef MARIN_RADIX16
cl_kernel first16 = nullptr, last16 = nullptr;

void middle(size_t reg, bool inverse, bool use16) {
    if (use16) {
        cl_kernel& kernel = inverse ? last16 : first16;
        if (!kernel) kernel = create_kernel_transform(inverse ? "backward16x16" : "forward16x16");
        ek_fb_0(kernel, 16, reg, 128);
    } else if (inverse) {
        backward256(reg, 4096, 9);
    } else {
        forward256(reg, 4096, 9);
    }
}
#endif

cl_kernel prepare_custom(const char *name) {
    if (_n != (1u << 24) || _reg_segmented || _aux_split || _weight_compact)
        throw std::runtime_error("benchmark needs flat, full tables");
    cl_kernel kernel = create_kernel_transform(name);
    _set_kernel_arg(kernel, 2, sizeof(cl_mem), &_weight);
    _set_kernel_arg(kernel, 3, sizeof(cl_mem), &_digit_width);
    return kernel;
}

void apply_custom(cl_kernel kernel, size_t src, size_t dst, size_t total, size_t local) {
    const uint64 source = src * _n, target = dst * _n;
    _set_kernel_arg(kernel, 4, sizeof(source), &source);
    _set_kernel_arg(kernel, 5, sizeof(target), &target);
    _execute_kernel(kernel, total, local);
}

void series(size_t reg, size_t scratch, unsigned count, unsigned variant,
            unsigned final_scale, bool paced) {
#ifdef MARIN_RADIX16
    constexpr unsigned last_variant = 3;
#else
    constexpr unsigned last_variant = 2;
#endif
    bool available = variant <= last_variant;
#ifdef MARIN_CENTER
    available = available || variant == 4 || variant == 5;
    if (variant == 4 && !paired_kernel) paired_kernel = create_kernel_transform("paired1024");
    if (variant == 5 && !private_kernel) private_kernel = create_kernel_transform("private1024");
#endif
    if (reg == scratch || reg >= 4 || scratch >= 4 || !count || !available ||
        (final_scale != 1 && final_scale != 3))
        throw std::invalid_argument("bad series");
    if ((variant == 1 || variant >= 3) && !join_kernel)
        join_kernel = prepare_custom("join64");
    if (variant == 2 && !pack_kernel) {
        pack_kernel = prepare_custom("split_back");
        unpack_kernel = prepare_custom("split_forward");
    }
    size_t current = reg, next = scratch;
    using Timer = std::chrono::steady_clock;
    auto begin = Timer::now();
    forward64_0(current);
    for (unsigned i = 1; i <= count; ++i) {
#ifdef MARIN_RADIX16
        middle(current, false, variant == 3);
        sqr1024(current);
        middle(current, true, variant == 3);
#else
        forward256(current, 4096, 9);
#ifdef MARIN_CENTER
        if (variant == 4) ek_fb_0(paired_kernel, 8, current, 256);
        else if (variant == 5) ek_fb_0(private_kernel, 16, current, 128);
        else sqr1024(current);
#else
        sqr1024(current);
#endif
        backward256(current, 4096, 9);
#endif
        if (i == count || variant == 0) {
            backward64_0(current);
            carry_weight_mul(current, i == count ? final_scale : 1);
            if (i != count) forward64_0(current);
        } else if (variant == 1 || variant >= 3) {
            const size_t groups = (_n / 128 + 13) / 14;
            apply_custom(join_kernel, current, next, groups * 256, 256);
            std::swap(current, next);
        } else {
            apply_custom(pack_kernel, current, next, _n / 8, 128);
            apply_custom(unpack_kernel, current, next, _n / 8, 128);
        }
        if (i == count && current != reg) copy(reg, current);
        if (i == count || i % 8 == 0) {
            finish_all_queues();
            if (paced) {
                const auto span = Timer::now() - begin;
                const double ms = std::chrono::duration<double, std::milli>(span).count();
                std::printf("ARITHMETIC %u %u %.5f\n", variant, (i-1) % 8 + 1, ms);
                std::this_thread::sleep_for(3 * span);
                begin = Timer::now();
            }
        }
    }
}
