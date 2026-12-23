cl_kernel trace_product_kernel = nullptr, trace_carry_kernel = nullptr;
static constexpr uint64 guarded = UINT64_MAX;

void prepare_trace() {
    if (_reg_segmented || _aux_split || _weight_compact || _reg_count != 8 || _n != (1u << 24))
        throw std::logic_error("invalid trace layout");
    trace_product_kernel = create_kernel_transform("trace_product");
    trace_carry_kernel = create_kernel_carry("trace_carry");
}

void clear_flag() {
    const uint32 zero = 0;
    _write_buffer(_carry, &zero, sizeof(zero), _n / 8 * sizeof(uint64));
}

bool flagged() {
    uint32 flag = 0;
    _read_buffer(_carry, &flag, sizeof(flag), _n / 8 * sizeof(uint64));
    if (flag > 1) throw std::runtime_error("invalid trace flag");
    return flag != 0;
}

void trace_finish(size_t dst, size_t previous) {
    const uint64 offset = dst * _n;
    const uint64 other = previous == guarded ? guarded : previous * _n;
    _set_kernel_arg(trace_carry_kernel, 4, sizeof(offset), &offset);
    _set_kernel_arg(trace_carry_kernel, 5, sizeof(other), &other);
    _execute_kernel(trace_carry_kernel, _n / 4, 1u << _lcwm_wg_size);
    _set_kernel_arg(_carry_weight_p2, carry_arg_base(), sizeof(offset), &offset);
    _execute_kernel(_carry_weight_p2, (_n / 4) >> _lcwm_wg_size);
}

void trace_inverse(size_t dst, size_t previous) {
    backward256(dst, 4096, 9);
    backward64_0(dst);
    trace_finish(dst, previous);
}

// Update V_i V_j - V_(i-j), using a prepared multiplicand unless squaring.
void trace_step(size_t dst, size_t rhs, size_t previous) {
    forward64_0(dst);
    forward256(dst, 4096, 9);
    if (dst == rhs) sqr1024(dst);
    else mul1024(dst, rhs);
    trace_inverse(dst, previous);
}

void trace_factor(size_t dst, size_t giant, size_t baby) {
    forward64_0(dst);
    forward256(dst, 4096, 9);
    const uint64 baby_offset = baby * _n;
    _set_kernel_arg(trace_product_kernel, 4, sizeof(baby_offset), &baby_offset);
    ek_mul(trace_product_kernel, 8, dst, giant, 256);
    trace_inverse(dst, guarded);
}
