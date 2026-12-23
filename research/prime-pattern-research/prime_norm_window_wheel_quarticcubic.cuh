#pragma once

// Included inside qgpu. The exit weights divide by 3*length, so neither
// direction of this cubic transform has a normalization.
template<auto P, bool inverse>
BOTH void cubic_dft(Pair (&z)[3], U gamma) {
    Pair sum = add<P>(z[1],z[2]);
    Pair mid = sub<P>(z[0],Pair{half_mod<P>(sum.x),half_mod<P>(sum.y)});
    Pair odd = times_i<P>(mul<P>(sub<P>(z[1],z[2]),gamma));
    z[0] = add<P>(z[0],sum);
    z[inverse ? 2 : 1] = add<P>(mid,odd);
    z[inverse ? 1 : 2] = sub<P>(mid,odd);
}

template<U P>
void prepare_cubic(View& view, const std::vector<Pair>& powers, U quarter) {
    static_assert(P%12 == 11);
    U three = encode<P>(3);
    U root = power<P>(three,(P+1)/4);
    if (mul<P>(root,root) != three) throw std::runtime_error("invalid cubic root");
    view.gamma = half_mod<P>(root);
    const Pair one{encode<P>(1),0};
    const Pair zeta{sub<P>(0,half_mod<P>(one.x)),view.gamma};
    const Pair twists[] = {one,zeta,conj<P>(zeta)};
    // The diagonal center consumes pairs in physical (h,u,x) order.
    std::vector<Pair> phase(3*length);
    for (int h = 0; h < 3; ++h) {
        for (int d = 0; d < length; ++d) {
            Pair shifted = mul<P>(powers[transpose(d)],twists[h]);
            phase[h*length+d] = mul<P>(add<P>(one,shifted),quarter);
        }
    }
    view.cubic_phase = upload(phase);
#ifdef QUARTIC_TRIPLE
    view.diagonal = upload(make_diagonal<P>(phase));
#endif
#ifdef QUARTIC_SHUFFLE
    prepare_shuffle<P>(view,phase);
#endif
}

#ifndef QUARTIC_HOST_TEST
// Before the barrier the three planes index consecutive blocks of j.
// After the barrier each of the four planes owns one evaluation root.
template<U modulus, bool single = false>
__global__ __launch_bounds__(256,3)
void cubic_project_kernel(View v, const S* data, Pair* rows) {
    constexpr auto P = arithmetic_modulus<modulus,single>();
    __shared__ Pair tile[4][3][8][8];
    int x = 8*blockIdx.x, y = 8*blockIdx.y;
    int col = threadIdx.x, row = threadIdx.y, plane = threadIdx.z;
    if (plane < 3) {
        int j = plane*length+(y+row)*side+x+col;
        Pair values[4];
        trace_pack<P,true>(v,data,values,j);
        #pragma unroll
        for (int k = 0; k < 4; ++k)
            tile[k][j%3][row][row^col] = values[k];
    }
    __syncthreads();
    Pair z[3];
    #pragma unroll
    for (int c = 0; c < 3; ++c) z[c] = tile[plane][c][col][row^col];
    cubic_dft<P,false>(z,v.gamma);
    int out = 3*plane*length+(x+row)*side+y+col;
    #pragma unroll
    for (int h = 0; h < 3; ++h) rows[out+h*length] = z[h];
}

template<U modulus, bool single = false>
__global__ __launch_bounds__(256,3)
void cubic_interpolate_kernel(View v, const Pair* rows, U* data) {
    constexpr auto P = arithmetic_modulus<modulus,single>();
    __shared__ Pair tile[4][3][8][8];
    int x = 8*blockIdx.x, y = 8*blockIdx.y;
    int col = threadIdx.x, row = threadIdx.y, plane = threadIdx.z;
    int in = 3*plane*length+(x+row)*side+y+col;
    Pair z[3];
    #pragma unroll
    for (int h = 0; h < 3; ++h) z[h] = rows[in+h*length];
    cubic_dft<P,true>(z,v.gamma);
    #pragma unroll
    for (int c = 0; c < 3; ++c) tile[plane][c][col][row^col] = z[c];
    __syncthreads();
    if (plane < 3) {
        int j = plane*length+(y+row)*side+x+col;
        Pair values[4];
        #pragma unroll
        for (int k = 0; k < 4; ++k)
            values[k] = tile[k][j%3][row][row^col];
        trace_unpack<P,true>(v,values,data,j);
    }
}
#endif
