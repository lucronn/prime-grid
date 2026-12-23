#pragma once

// Include inside qgpu after spectral() and, on the device, fft512().
static_assert(side == 512 && length == side*side && sizeof(Pair) == 16);

// In transposed storage (u,x) represents k=u+side*x. Negating k
// borrows from x precisely when u is nonzero.
BOTH int inner_partner(int u, int x) {
    return (side-x-(u != 0)) & (side-1);
}

// One representative per pair of rows (h,u), (-h,-u). First take
// h=0 with u=0..256, then h=1 with every u (its partner has h=2).
constexpr int inner_binary_groups = side/2+1;
constexpr int inner_groups = inner_binary_groups+side;

BOTH int inner_row(int group) {
    return group < inner_binary_groups ? group : side+group-inner_binary_groups;
}

BOTH int inner_opposite(int row) {
    int h = row/side, u = row%side;
    return (h == 0 ? 0 : 3-h)*side + (side-u)%side;
}

// Arguments always hold separate copies, including at a fixed point.
// center() supplies the factor three for the original endpoint weights.
template<U P>
BOTH void inner_six_pair(Pair (&left)[3], Pair (&right)[3], Pair binary_phase) {
    Pair diff[3];
    #pragma unroll
    for (int c = 0; c < 3; ++c) {
        Pair d = sub<P>(left[c],conj<P>(right[c]));
        diff[c] = {half_mod<P>(d.x),half_mod<P>(d.y)};
    }
    center<P>(left[0],left[1],left[2]);
    center<P>(right[0],right[1],right[2]);
    center<P>(diff[0],diff[1],diff[2]);
    #pragma unroll
    for (int c = 0; c < 3; ++c) {
        Pair delta = add<P>(diff[c],mul<P>(diff[(c+2)%3],binary_phase));
        left[c] = sub<P>(left[c],delta);
        right[c] = sub<P>(right[c],conj<P>(delta));
    }
}

// After the endpoint cubic DFT, the cyclic shift acts by zeta^h.
// phase = (1+omega^k*zeta^h)/4. The unscaled inverse cubic DFT
// supplies the same factor three as center() above.
template<auto P>
BOTH void inner_diag_pair(Pair& left, Pair& right, Pair phase) {
    Pair diff = sub<P>(left,conj<P>(right));
    Pair delta = mul<P>(square<P>(diff),phase);
    left = sub<P>(square<P>(left),delta);
    right = sub<P>(square<P>(right),conj<P>(delta));
}

#ifdef QUARTIC_TRIPLE
template<U P>
std::vector<PhaseGroup> make_diagonal(const std::vector<Pair>& phase) {
    if (phase.size() != 3*length) throw std::runtime_error("wrong center phase size");
    std::vector<PhaseGroup> packed(inner_groups);
    for (int group = 0; group < inner_groups; ++group) {
        const Pair* row = phase.data()+inner_row(group)*side;
        for (int t = 0; t < 128; ++t) {
            U sums[4];
            for (int j = 0; j < 4; ++j) {
                Pair c = row[t+128*j];
                sums[j] = add<P>(c.x,c.y);
            }
            packed[group].coeff[0][t] = {row[t].y,row[t+128].y};
            packed[group].coeff[1][t] = {sums[0],sums[1]};
            packed[group].coeff[2][t] = {sums[2],sums[3]};
        }
    }
    return packed;
}

// C_j = (1+i^j q)/4 = c_j+i*d_j. The next sum S_(j+1) is
// c_j-d_j, and d_(j+2) = -d_j. Six words serve four rotations.
template<U P>
BOTH void diagonal_four(Pair (&left)[4], Pair (&right)[4], const PhaseGroup& group, unsigned t) {
    const Pair imag = group.coeff[0][t];
    const Pair first = group.coeff[1][t], last = group.coeff[2][t];
    const U sums[] = {first.x,first.y,last.x,last.y};
    #pragma unroll
    for (unsigned j = 0; j < 4; ++j) {
        const Pair z = square<P>(sub<P>(left[j],conj<P>(right[j])));
        const U common = mul<P>(add<P>(z.x,z.y),j%2 ? imag.y : imag.x);
        const U x = mul<P>(z.x,sums[j]);
        const U y = mul<P>(z.y,sums[(j+1)%4]);
        const Pair delta = j < 2 ? Pair{sub<P>(x,common),add<P>(y,common)}
                                 : Pair{add<P>(x,common),sub<P>(y,common)};
        left[j] = sub<P>(square<P>(left[j]),delta);
        right[j] = sub<P>(square<P>(right[j]),conj<P>(delta));
    }
}
#endif

#ifndef QUARTIC_HOST_TEST
namespace inner_detail {

// Each y owns a separate shared row and all 64 lanes of its FFT.
// Synchronize both sides of every change in the use of shared storage.
template<auto P, bool fold = false, class Table>
__device__ __forceinline__ void forward(const Pair* row, Pair* scratch, const Table* small) {
    Pair v[8];
    #pragma unroll
    for (int j = 0; j < 8; ++j) v[j] = row[threadIdx.x+64*j];
    fft512<false,P,fold>(v,scratch,small);
    __syncthreads();
    #pragma unroll
    for (int j = 0; j < 8; ++j) scratch[threadIdx.x+64*j] = v[j];
    __syncthreads();
}

template<auto P, bool fold = false, class Table>
__device__ __forceinline__ void inverse(Pair* row, Pair* scratch, const Table* small,
                                        bool commit) {
    __syncthreads();
    Pair v[8];
    #pragma unroll
    for (int j = 0; j < 8; ++j) v[j] = scratch[threadIdx.x+64*j];
    __syncthreads();
    fft512<true,P,fold>(v,scratch,small);
    if (commit) {
        #pragma unroll
        for (int j = 0; j < 8; ++j) row[threadIdx.x+64*j] = v[j];
    }
}

} // namespace inner_detail

// The first three rows hold the cubic components at u, the last three
// at -u. For u=0 or 256 the two copies are deliberately independent.
// Only the first copy commits, including at k=0 and k=length/2.
template<U P>
__global__ __launch_bounds__(384)
void inner_six_kernel(Pair* rows, const Pair* small, const Pair* binary_phase) {
    __shared__ Pair scratch[6][side];
    int u = blockIdx.x, other = inner_opposite(u);
    int r = threadIdx.y;
    Pair* row = rows+(3*blockIdx.y+r%3)*length+(r < 3 ? u : other)*side;
    inner_detail::forward<P>(row,scratch[r],small);

    // x -> inner_partner(u,x) is a bijection. Each shared element is
    // read and replaced by exactly one thread, even for duplicated rows.
    #pragma unroll 1
    for (int x = threadIdx.x+64*r; x < side; x += 6*64) {
        int mate = inner_partner(u,x);
        Pair left[3], right[3];
        #pragma unroll
        for (int c = 0; c < 3; ++c) {
            left[c] = scratch[c][x];
            right[c] = scratch[c+3][mate];
        }
        inner_six_pair<P>(left,right,binary_phase[u+side*x]);
        #pragma unroll
        for (int c = 0; c < 3; ++c) {
            scratch[c][x] = left[c];
            scratch[c+3][mate] = right[c];
        }
    }
    inner_detail::inverse<P>(row,scratch[r],small,r < 3 || u != other);
}

// Standalone diagonal correction. Here both sides share global storage,
// so process a self-paired row only once per unordered slot pair.
template<U P>
__global__ __launch_bounds__(128)
void inner_split_kernel(Pair* rows, const Pair* phase) {
    int row = inner_row(blockIdx.y), other = inner_opposite(row);
    int x = blockIdx.x*blockDim.x+threadIdx.x;
    int mate = inner_partner(row%side,x);
    if (row == other && x > mate) return;
    Pair* base = rows+3*length*blockIdx.z;
    int i = row*side+x, j = other*side+mate;
    Pair left = base[i], right = base[j];
    inner_diag_pair<P>(left,right,phase[i]);
    base[i] = left;
    if (i != j) base[j] = right;
}

template<auto P>
__device__ __forceinline__ void inner_correction(Pair (&scratch)[2][side], int first,
                                                 unsigned t, const Pair* phase) {
    #pragma unroll
    for (int j = 0; j < 4; ++j) {
        int x = t+128*j;
        int mate = inner_partner(first%side,x);
        Pair left = scratch[0][x], right = scratch[1][mate];
        inner_diag_pair<P>(left,right,phase[first*side+x]);
        scratch[0][x] = left;
        scratch[1][mate] = right;
    }
}

#ifdef QUARTIC_TRIPLE
template<U P>
__device__ __forceinline__ void inner_correction(Pair (&scratch)[2][side], int first,
                                                 unsigned t, const PhaseGroup* phase) {
    Pair left[4], right[4];
    #pragma unroll
    for (int j = 0; j < 4; ++j) {
        int x = t+128*j;
        left[j] = scratch[0][x];
        right[j] = scratch[1][inner_partner(first%side,x)];
    }
    diagonal_four<P>(left,right,phase[blockIdx.x],t);
    #pragma unroll
    for (int j = 0; j < 4; ++j) {
        int x = t+128*j;
        scratch[0][x] = left[j];
        scratch[1][inner_partner(first%side,x)] = right[j];
    }
}
#endif

template<U modulus, class Table = Pair, class Phase = Pair, bool single = false, bool fold = false>
__global__ __launch_bounds__(128,4)
void inner_two_kernel(Pair* rows, const Table* small, const Phase* phase) {
    constexpr auto P = arithmetic_modulus<modulus,single>();
    __shared__ Pair scratch[2][side];
    int first = inner_row(blockIdx.x), other = inner_opposite(first);
    int r = threadIdx.y;
    Pair* row = rows+3*length*blockIdx.y+(r == 0 ? first : other)*side;
    inner_detail::forward<P,fold>(row,scratch[r],small);
    inner_correction<P>(scratch,first,threadIdx.x+64*r,phase);
    inner_detail::inverse<P,fold>(row,scratch[r],small,r == 0 || first != other);
}

template<U P>
inline void inner_six(Pair* rows, const Pair* small, const Pair* binary_phase) {
    inner_six_kernel<P><<<dim3(inner_binary_groups,planes/3),dim3(64,6)>>>(
        rows,small,binary_phase);
}

template<U P>
inline void inner_split(Pair* rows, const Pair* small, const Pair* phase) {
    rows512<false,P>(rows,planes*side,small);
    inner_split_kernel<P><<<dim3(side/128,inner_groups,planes/3),128>>>(rows,phase);
    rows512<true,P>(rows,planes*side,small);
}

template<U P, bool single = false, bool fold = false, class Table, class Phase>
inline void inner_two(Pair* rows, const Table* small, const Phase* phase) {
    inner_two_kernel<P,Table,Phase,single,fold>
        <<<dim3(inner_groups,planes/3),dim3(64,2)>>>(rows,small,phase);
}
#endif
