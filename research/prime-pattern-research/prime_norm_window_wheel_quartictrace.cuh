#pragma once

// Included inside qgpu for f(X) = X^4+tX^3+vX^2+1.
namespace trace_detail {

static_assert(carry_detail::quartic_t == 1 || carry_detail::quartic_t == -1);
static_assert(-239 <= carry_detail::quartic_v && carry_detail::quartic_v <= 239);

struct Digits { S x, y; };

// Every pointer below starts at an even word in a cudaMalloc allocation.
// Explicit PTX transfers two words without aliasing the scalar arrays.
BOTH Digits load_digits(const S* src) {
#ifdef __CUDA_ARCH__
    Digits result;
    asm("ld.global.v2.s64 {%0, %1}, [%2];"
        : "=l"(result.x), "=l"(result.y) : "l"(src));
    return result;
#else
    return {src[0],src[1]};
#endif
}

BOTH void store(U* dst, Pair z) {
#ifdef __CUDA_ARCH__
    asm volatile("st.global.v2.u64 [%0], {%1, %2};"
                 :: "l"(dst), "l"(z.x), "l"(z.y) : "memory");
#else
    dst[0] = z.x;
    dst[1] = z.y;
#endif
}

template<auto P> BOTH Pair weighted(Pair z, const U* table) {
#ifdef __CUDA_ARCH__
    Pair w;
    asm("ld.global.v2.u64 {%0, %1}, [%2];"
        : "=l"(w.x), "=l"(w.y) : "l"(table));
    return {mul<P>(z.x,w.x),mul<P>(z.y,w.y)};
#else
    return {mul<P>(z.x,table[0]),mul<P>(z.y,table[1])};
#endif
}

template<U P> BOTH Pair reduce(Digits d) {
    return {U(d.x)+(d.x < 0 ? P : 0), U(d.y)+(d.y < 0 ? P : 0)};
}

// Newton sums through degree three for t^2 = 1. The partial sums have
// magnitude at most 484 and 718 times (2^53+1). Combining them in signed
// arithmetic is safe up to a total coefficient norm of 1023.
template<U P> BOTH Pair digit_trace(Digits a, Digits b, Digits c, Digits d) {
    constexpr int t = carry_detail::quartic_t, v = carry_detail::quartic_v;
    constexpr int s2 = 1-2*v, s3 = t*(3*v-1);
    constexpr int norm = 5+(s2 < 0 ? -s2 : s2)+(s3 < 0 ? -s3 : s3);
    Digits low{4*a.x-t*b.x+s2*c.x,4*a.y-t*b.y+s2*c.y};
    Digits high{s3*d.x,s3*d.y};
    if constexpr (norm > 1023)
        return add<P>(reduce<P>(low),reduce<P>(high));
    else
        return reduce<P>({low.x+high.x,low.y+high.y});
}

template<U P> BOTH Pair dot(const Pair (&delta)[3], const U (&coeff)[4]) {
    Pair first = add<P>(mul<P>(delta[0],coeff[0]),mul<P>(delta[1],coeff[1]));
    return add<P>(first,mul<P>(delta[2],coeff[2]));
}

} // namespace trace_detail

// For b in [0,3), j=d+b*length pairs the adjacent digits 2j, 2j+1.
// The full control keeps this layout and evaluates all four roots.
template<auto P, bool full = false>
BOTH void trace_pack(const View& v, const S* digits, Pair (&z)[4], int j) {
    using namespace trace_detail;
    const S* src = digits+2*j;
    Digits a = load_digits(src), b = load_digits(src+sites);
    Digits c = load_digits(src+2*sites), d = load_digits(src+3*sites);
    Pair remaining{};
    if constexpr (!full) remaining = digit_trace<P>(a,b,c,d);
    Pair d0 = reduce<P>(a), d1 = reduce<P>(b), d2 = reduce<P>(c), d3 = reduce<P>(d);
    constexpr int roots = full ? 4 : 3;
    #pragma unroll
    for (int k = 0; k < roots; ++k) {
        U x = v.x[k];
        Pair value = add<P>(mul<P>(d3,x),d2);
        value = add<P>(mul<P>(value,x),d1);
        value = add<P>(mul<P>(value,x),d0);
        if constexpr (!full) remaining = sub<P>(remaining,value);
        z[k] = weighted<P>(value,v.entry+k*sites+2*j);
    }
    if constexpr (!full) z[3] = weighted<P>(remaining,v.entry+3*sites+2*j);
}

template<auto P, bool full = false>
BOTH void trace_unpack(const View& v, const Pair (&z)[4], U* output, int j) {
    using namespace trace_detail;
    const U* table = v.exit+2*j;
    U* dst = output+2*j;
    if constexpr (full) {
        // Original exit weights and complete inverse Vandermonde matrix.
        Pair values[4];
        #pragma unroll
        for (int k = 0; k < 4; ++k)
            values[k] = weighted<P>(z[k],table+k*sites);
        #pragma unroll
        for (int row = 0; row < 4; ++row) {
            Pair result{0,0};
            #pragma unroll
            for (int k = 0; k < 4; ++k)
                result = add<P>(result,mul<P>(values[k],v.inverse[row][k]));
            store(dst+row*sites,result);
        }
        return;
    }
    // Trace exit weights already divide by f'(x_k). The columns of v.inverse
    // are the numerators (x^3+t*x^2+v*x, x^2+t*x+v, x+t, 1) in Montgomery form.
    Pair last = weighted<P>(z[3],table+3*sites);
    Pair sum = last, delta[3];
    #pragma unroll
    for (int k = 0; k < 3; ++k) {
        Pair value = weighted<P>(z[k],table+k*sites);
        delta[k] = sub<P>(value,last);
        sum = add<P>(sum,value);
    }
    // Subtracting the last channel leaves the row sums 0,2v,3t,4.
    store(dst+3*sites,sum);
    store(dst,dot<P>(delta,v.inverse[0]));
    Pair twice = add<P>(last,last);
    Pair three = add<P>(twice,last);
    if constexpr (carry_detail::quartic_t == 1)
        store(dst+2*sites,add<P>(dot<P>(delta,v.inverse[2]),three));
    else
        store(dst+2*sites,sub<P>(dot<P>(delta,v.inverse[2]),three));

    constexpr int coefficient = 2*carry_detail::quartic_v;
    Pair linear = dot<P>(delta,v.inverse[1]);
    if constexpr (coefficient != 0) {
        constexpr U scale = coefficient < 0 ? -coefficient : coefficient;
        Pair correction;
        if constexpr (scale == 2) {
            correction = twice;
        } else if constexpr (scale == 14) {
            Pair seven = add<P>(add<P>(three,three),last);
            correction = add<P>(seven,seven);
        } else {
            // scale*R mod P = scale*(R-P) for these near-2^64 fields.
            static_assert(-P <= (P-1)/478);
            correction = mul<P>(last,scale*(-P));
        }
        if constexpr (coefficient < 0)
            linear = sub<P>(linear,correction);
        else
            linear = add<P>(linear,correction);
    }
    store(dst+sites,linear);
}

#ifndef QUARTIC_HOST_TEST
// Launch (side/8,side/8) blocks of (8,8,3). The natural-order side
// fixes b per plane while the FFT side fixes c=j mod 3. Each group of
// eight lanes transfers 128 contiguous bytes. XOR permutes the eight
// shared-memory bank groups in either direction with no padding.
template<U P, bool full = false>
__global__ __launch_bounds__(192,4)
void trace_project_kernel(View v, const S* data, Pair* rows) {
    __shared__ Pair tile[4][3][8][8];
    int x = 8*blockIdx.x, y = 8*blockIdx.y;
    int col = threadIdx.x, row = threadIdx.y, plane = threadIdx.z;
    int d = (y+row)*side+x+col;
    int j = d+plane*length;
    int out = plane*length+(x+row)*side+y+col;
    Pair z[4];
    trace_pack<P,full>(v,data,z,j);
    #pragma unroll
    for (int k = 0; k < 4; ++k)
        tile[k][j%3][row][row^col] = z[k];
    __syncthreads();
    // Explicit components preserve vector loads and stores in LLVM PTX.
    #pragma unroll
    for (int k = 0; k < 4; ++k) {
        Pair value = tile[k][plane][col][row^col];
        rows[3*k*length+out] = {value.x,value.y};
    }
}

template<U P, bool full = false>
__global__ __launch_bounds__(192,4)
void trace_interpolate_kernel(View v, const Pair* rows, U* data) {
    __shared__ Pair tile[4][3][8][8];
    int x = 8*blockIdx.x, y = 8*blockIdx.y;
    int col = threadIdx.x, row = threadIdx.y, plane = threadIdx.z;
    int d = (y+row)*side+x+col;
    int j = d+plane*length;
    int in = plane*length+(x+row)*side+y+col;
    #pragma unroll
    for (int k = 0; k < 4; ++k) {
        Pair value = rows[3*k*length+in];
        tile[k][plane][col][row^col] = {value.x,value.y};
    }
    __syncthreads();
    Pair z[4];
    #pragma unroll
    for (int k = 0; k < 4; ++k)
        z[k] = tile[k][j%3][row][row^col];
    trace_unpack<P,full>(v,z,data,j);
}
#endif
