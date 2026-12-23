// Included inside qgpu after inner.cuh. The CPU lane verifier includes
// the kernel a second time with suspend points at shuffles and barriers.
#ifndef QUARTIC_SHUFFLE_EMULATE
template<U P>
void prepare_shuffle(View& view, const std::vector<Pair>& phase) {
    if (phase.size() != 3*length) throw std::runtime_error("wrong diagonal phase size");
    std::vector<Pair> packed(inner_groups*side);
    for (int group = 0; group < inner_groups; ++group) {
        int first = inner_row(group);
        for (int j = 0; j < 4; ++j) {
            for (int s = 0; s < 64; ++s) {
                int target = group*side+128*j+2*s;
                packed[target] = phase[first*side+s+64*j];
                // Odd lanes own the other row, so the two arguments of
                // inner_diag_pair are exchanged and its phase conjugated.
                packed[target+1] = conj<P>(phase[first*side+s+64*(7-j)]);
            }
        }
    }
    view.shuffled_phase = upload(packed);
}

#ifndef QUARTIC_HOST_TEST
__device__ __forceinline__ Pair neighbor_pair(Pair value) {
    constexpr unsigned mask = 0xffffffffu;
    return {__shfl_xor_sync(mask,value.x,1),__shfl_xor_sync(mask,value.y,1)};
}
#endif
#endif

#if !defined(QUARTIC_HOST_TEST) || defined(QUARTIC_SHUFFLE_EMULATE)
template<U P>
#ifdef QUARTIC_SHUFFLE_EMULATE
QUARTIC_SHUFFLE_EMULATE
#else
__global__ __launch_bounds__(128,4) void
#endif
shuffle_two_kernel(Pair* rows, const Turn* roots, const Pair* small, const Pair* phase) {
    __shared__ Pair scratch[2][side];
    const unsigned lane = threadIdx.x, row = threadIdx.y;
    const unsigned low = lane%8, high = lane/8;
    const int first = inner_row(blockIdx.x), other = inner_opposite(first);
    Pair* data = rows+3*length*blockIdx.y+(row ? other : first)*side;
    const U cosine = fft512_detail::cosine64(roots);
    // The right frequency for u=0 is -x instead of 511-x. Shifting
    // its input by w^n moves the desired value into the complement slot.
    const bool shift = row && first%side == 0;
    Pair v[8];
    #pragma unroll
    for (unsigned j = 0; j < 8; ++j) v[j] = data[lane+64*j];
    if (shift) {
        #pragma unroll
        for (unsigned j = 0; j < 8; ++j) v[j] = mul<P>(v[j],small[lane+64*j]);
    }

    fft512_detail::eight<false,P>(v,cosine);
    #pragma unroll
    for (unsigned j = 0; j < 8; ++j) scratch[row][low+8*j+64*high] = v[j];
    __syncthreads();
    #pragma unroll
    for (unsigned j = 0; j < 8; ++j) v[j] = scratch[row][lane+64*j];
    fft512_detail::rotate<false,P>(v,8*high,roots);
    fft512_detail::eight<false,P>(v,cosine);
    __syncthreads();
    #pragma unroll
    for (unsigned j = 0; j < 8; ++j) scratch[row][(high^low)+8*j+64*low] = v[j];
    __syncthreads();

    // Each neighbor owns frequency 511-x in its reversed register order.
    const unsigned t = lane+64*row;
    const unsigned which = t&1;
    const unsigned frequency = which ? 63-t/2 : t/2;
    #pragma unroll
    for (unsigned j = 0; j < 8; ++j) v[j] = scratch[which][(frequency^j)+64*j];
    fft512_detail::rotate<false,P>(v,frequency,roots);
    fft512_detail::eight<false,P>(v,cosine);
    #pragma unroll
    for (unsigned j = 0; j < 4; ++j) {
        Pair right = neighbor_pair(v[7-j]);
        inner_diag_pair<P>(v[j],right,phase[blockIdx.x*side+128*j+t]);
        v[7-j] = neighbor_pair(right);
    }

    // The adjoint reverses both transposes. No full-row exchange is
    // needed between the last forward and first inverse butterflies.
    fft512_detail::eight<true,P>(v,cosine);
    fft512_detail::rotate<true,P>(v,frequency,roots);
    __syncthreads();
    #pragma unroll
    for (unsigned j = 0; j < 8; ++j) scratch[which][(frequency^j)+64*j] = v[j];
    __syncthreads();
    #pragma unroll
    for (unsigned j = 0; j < 8; ++j) v[j] = scratch[row][(high^low)+8*j+64*low];
    fft512_detail::eight<true,P>(v,cosine);
    fft512_detail::rotate<true,P>(v,8*high,roots);
    __syncthreads();
    #pragma unroll
    for (unsigned j = 0; j < 8; ++j) scratch[row][lane+64*j] = v[j];
    __syncthreads();
    #pragma unroll
    for (unsigned j = 0; j < 8; ++j) v[j] = scratch[row][low+8*j+64*high];
    fft512_detail::eight<true,P>(v,cosine);
    if (!row || first != other) {
        if (shift) {
            #pragma unroll
            for (unsigned j = 0; j < 8; ++j) v[j] = mul<P>(v[j],conj<P>(small[lane+64*j]));
        }
        #pragma unroll
        for (unsigned j = 0; j < 8; ++j) data[lane+64*j] = v[j];
    }
}
#endif
