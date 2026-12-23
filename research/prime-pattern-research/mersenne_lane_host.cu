// Entry points for one NVRTC module. PRPLL stores its input as signed Word2
// values after the host transpose, before division into the two primary fields.
using PackedPlane = Plane<true>;

extern "C" __global__ void m19Pack(const longlong2* words, PackedPlane out) {
    const unsigned line = blockIdx.x;
    const unsigned lane = threadIdx.x;
    // pfaPair(lane, line), with binary height 1024 and 2^20 == 1 mod 5.
    const unsigned q = lane*1024 + line%1024;
    const unsigned pair = q + (1u << 20)*((line%5 + 5 - q%5)%5);
    constexpr unsigned r = EXP%N;
    const unsigned f = unsigned((2ull*pair*(N-r))%N);
    const auto even = lane_carry::phase(f);
    const auto odd = lane_carry::phase(f + (f < r ? N : 0u) - r);
    Pair sum{};
    // Advancing by 128 columns adds 5N/8 words. For EXP == 5 mod 8
    // the phase therefore decreases by one slot of size N/8.
    #pragma unroll
    for (unsigned i = 0; i < 8; ++i) {
        const auto digit = words[line*1024 + lane + 128*i];
        sum.a += lane_carry::foldDigit(digit.x, (even.first-i)&7);
        sum.b += lane_carry::foldDigit(digit.y, (odd.first-i)&7);
    }
    out.write((line%5)*L + lane_binary::carryOffset(pair),
              {lane_carry::reweight(sum.a, even), lane_carry::reweight(sum.b, odd)});
}

extern "C" __global__ __launch_bounds__(512, 2)
void m19Forward1(PackedPlane input, PackedPlane output, const Pair* powers) {
    lane_binary::pass<false, true, true, true>(input, output, powers);
}

extern "C" __global__ __launch_bounds__(512, 2)
void m19Forward2(PackedPlane input, PackedPlane output, const Pair* powers) {
    lane_binary::pass<false, true, false, true>(input, output, powers);
}

extern "C" __global__ __launch_bounds__(512, 2)
void m19Inverse1(PackedPlane input, PackedPlane output, const Pair* powers) {
    lane_binary::pass<true, true, true, true>(input, output, powers);
}

extern "C" __global__ __launch_bounds__(512, 2)
void m19Inverse2(PackedPlane input, PackedPlane output, const Pair* powers) {
    lane_binary::pass<true, true, false, true>(input, output, powers);
}

extern "C" __global__ void m19Square(PackedPlane left, PackedPlane right, const Pair* powers) {
    stage::combineRows<false>(left, right, powers, blockIdx.x*blockDim.x + threadIdx.x);
}

extern "C" __global__ void m19Product(PackedPlane left, PackedPlane right, const Pair* powers) {
    stage::combineRows<true>(left, right, powers, blockIdx.x*blockDim.x + threadIdx.x);
}
