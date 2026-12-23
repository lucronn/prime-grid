// cl_kernel retains its OpenCL program, so the three versions can share
// the same queues, tables, register allocation and benchmark inputs.
struct FieldKernels {
    cl_kernel forward, backward, middle, inverse, square, prepare, multiply, carry, finish, join;
};
FieldKernels variants[3]{};

void field_mode(unsigned mode) {
    if (mode > 2) throw std::invalid_argument("invalid field mode");
    const auto& k = variants[mode];
    _forward64_0 = k.forward;
    _backward64_0 = k.backward;
    _forward256 = k.middle;
    _backward256 = k.inverse;
    _sqr1024 = k.square;
    _forward_mul1024 = k.prepare;
    _mul1024 = k.multiply;
    _carry_weight_mul_p1 = k.carry;
    _carry_weight_p2 = k.finish;
    join_kernel = k.join;
}

void check_words(unsigned mode) {
    constexpr uint64 B = 1ull << 32, P = MOD_P;
    const uint64 edge[] = {0, 1, 2, B-2, B-1, B, B+1, P/2, P/2+1,
                          P-B, P-2, P-1, P, P+1, UINT64_MAX-1, UINT64_MAX};
    constexpr size_t count = 65536;
    std::vector<uint64> data(8*count), expected(8*count);
    uint64 state = 17761;
    auto sample = [&]() {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        return state;
    };
    using Wide = __uint128_t;
    for (size_t i = 0; i < count; ++i) {
        const uint64 x = i < 256 ? edge[i/16] : sample();
        const uint64 y = i < 256 ? edge[i%16] : sample();
        data[8*i] = x;
        data[8*i+1] = y;
        auto* ref = &expected[8*i];
        ref[0] = Wide(x)*y % P;
        ref[1] = Wide(x)*x % P;
        ref[2] = (Wide(x) << 48) % P;
        ref[3] = ref[5] = (Wide(x) + y) % P;
        ref[4] = ref[6] = (Wide(x) + P - y%P) % P;
        ref[7] = ((Wide(y) << 64) | x) % P;
    }
    write_reg_part(data.data(), data.size(), 0, 0);
    cl_kernel test = create_kernel_transform("check_words");
    _execute_kernel(test, count, 128);
    _read_field_buffer(_reg, data.data(), data.size()*sizeof(uint64));
    for (size_t i = 0; i < data.size(); ++i) {
        const size_t op = i % 8;
        if (op == 5 || op == 6) data[i] %= P;
        if (data[i] != expected[i])
            throw std::runtime_error("field arithmetic mismatch at word " + std::to_string(i));
    }
    std::printf("PASS mode %u field checks %zu\n", mode, data.size());
}

void load_variants(std::string source) {
    variants[0] = {_forward64_0, _backward64_0, _forward256, _backward256, _sqr1024,
                   _forward_mul1024, _mul1024, _carry_weight_mul_p1, _carry_weight_p2,
                   prepare_custom("join64")};
    const std::string prefix = "#define FIELD_MODE ";
    const auto pos = source.find(prefix);
    if (pos == std::string::npos) throw std::runtime_error("field mode missing");
    for (unsigned mode = 1; mode <= 2; ++mode) {
        source[pos + prefix.size()] = char('0' + mode);
        clear_program();
        load_program(source);
        variants[mode] = {
            create_kernel_transform("forward64_0"), create_kernel_transform("backward64_0"),
            create_kernel_transform("forward256"), create_kernel_transform("backward256"),
            create_kernel_transform("sqr1024"), create_kernel_transform("forward_mul1024"),
            create_kernel_transform("mul1024"), create_kernel_carry("carry_weight_mul_p1"),
            create_kernel_carry("carry_weight_p2"), prepare_custom("join64")
        };
        check_words(mode);
    }
    field_mode(0);
}
