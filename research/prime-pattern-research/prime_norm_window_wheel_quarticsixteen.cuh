// Included inside qgpu. The host verifier includes the kernel a second
// time, turning its block barriers into coroutine suspension points.
#ifndef QUARTIC_SIXTEEN_EMULATE
template<U P>
void prepare_sixteen(View& view, const std::vector<Pair>& powers, Pair rho) {
    const Pair one{encode<P>(1),0};
    const U eighth = half_mod<P>(half_mod<P>(half_mod<P>(one.x)));
    std::vector<Pair> bridge(length), scaled(length);
    for (int n = 0; n < side; ++n) {
        for (int u = 0; u < side; ++u) {
            const int d = u <= side/2 ? u : u-side;
            const int slot = n*side+u;
            bridge[slot] = powers[(length+n*d)%length];
            // The fused inverse reads this same natural index, conjugated.
            scaled[slot] = mul<P>(bridge[slot],eighth);
        }
    }
    view.signed_middle = upload(bridge);
    view.scaled_middle = upload(scaled);

    const Pair zeta{sub<P>(0,half_mod<P>(one.x)),view.gamma};
    const Pair root = square<P>(rho);
    Pair half_powers[side+1];
    half_powers[0] = one;
    for (int i = 1; i <= side; ++i) half_powers[i] = mul<P>(half_powers[i-1],root);
    std::vector<U> phase(inner_groups*3*side);
    for (int group = 0; group < inner_groups; ++group) {
        const int first = inner_row(group), u = first%side;
        Pair alpha = u <= side/2 ? half_powers[u] : conj<P>(half_powers[side-u]);
        // The representative has h=0 or h=1 and zeta^(2h) squares to zeta^h.
        if (first >= side) alpha = mul<P>(alpha,conj<P>(zeta));
        for (int s = 0; s < 64; ++s) {
            const Pair odd{alpha.y,sub<P>(0,alpha.x)};
            for (int x = 0; x < 8; ++x) {
                const Pair z = mul<P>(odd,powers[side*s*x]);
                const int slot = group*3*side+(x/2)*384+(x%2)*64+s;
                phase[slot] = z.x;
                phase[slot+128] = sub<P>(z.y,z.x);
                phase[slot+256] = add<P>(z.x,z.y);
            }
            alpha = mul<P>(alpha,half_powers[side]);
        }
    }
    view.sixteen_phase = upload(phase);
}

namespace sixteen_detail {
template<bool inverse, U P>
BOTH Pair odd_product(Pair z, const U* coefficient) {
    const U a = mul<P>(z.y,coefficient[128]);
    const U b = mul<P>(z.x,coefficient[256]);
    if constexpr (inverse) {
        U c = mul<P>(add<P>(z.x,z.y),coefficient[0]);
        return {add<P>(c,a),sub<P>(c,b)};
    } else {
        U c = mul<P>(sub<P>(z.x,z.y),coefficient[0]);
        return {sub<P>(c,a),sub<P>(b,c)};
    }
}

// Multiply by w^(64+128*row) or its conjugate, using two products.
template<bool inverse, U P>
BOTH Pair eighth_turn(Pair z, U cosine, unsigned row) {
    Pair v{add<P>(z.x,z.y),sub<P>(z.y,z.x)};
    if constexpr (!inverse) v = times_i<P>(v);
    if (row) {
        if constexpr (inverse) v = {v.y,sub<P>(0,v.x)};
        else v = times_i<P>(v);
    }
    return mul<P>(v,cosine);
}

template<bool inverse, U P>
BOTH void pre(Pair (&v)[8], U cosine, unsigned row) {
    // a=2, r=2*row and 2*row+1.
    if (row) {
        if constexpr (inverse) v[2] = {v[2].y,sub<P>(0,v[2].x)};
        else v[2] = times_i<P>(v[2]);
    }
    v[6] = eighth_turn<inverse,P>(v[6],cosine,row);
}

template<bool inverse, U P>
BOTH void post(Pair (&v)[8], const Turn* roots, U cosine, unsigned row) {
    // Only odd a remains. Its r=0,1,2,3 slots are 1,5,3,7.
    const unsigned exponent = 32+64*row;
    v[5] = turn_product<inverse,P>(v[5],exponent,roots);
    v[3] = eighth_turn<inverse,P>(v[3],cosine,row);
    v[7] = turn_product<inverse,P>(v[7],3*exponent,roots);
}

BOTH unsigned address(unsigned lane, unsigned x) {
    return (lane^x)+64*x;
}

// The four crossing registers for side 0 are 2,3,6,7 and for side 1
// are 0,1,4,5. Keep all subscripts constant within a warp.
template<bool read, unsigned start>
BOTH void transfer(Pair (&v)[8], Pair* scratch, unsigned lane, unsigned source) {
    #pragma unroll
    for (unsigned k = 0; k < 4; ++k) {
        const unsigned reg = start+4*(k/2)+k%2;
        const unsigned slot = address(lane,source+2*k);
        if constexpr (read) v[reg] = scratch[slot];
        else scratch[slot] = v[reg];
    }
}

template<bool read>
BOTH void exchange(Pair (&v)[8], Pair* scratch, unsigned lane, unsigned row, unsigned source) {
    if (row) transfer<read,0>(v,scratch,lane,source);
    else transfer<read,2>(v,scratch,lane,source);
}

template<U P>
BOTH void square_four(Pair& a, Pair& b, Pair& c, Pair& d) {
    fft512_detail::four<P>(a,b,c,d);
    a = square<P>(a);
    b = square<P>(b);
    c = square<P>(c);
    d = square<P>(d);
    fft512_detail::four<P>(a,b,c,d);
    const Pair swap = b;
    b = d;
    d = swap;
}
} // namespace sixteen_detail
#endif

#if !defined(QUARTIC_HOST_TEST) || defined(QUARTIC_SIXTEEN_EMULATE)
template<U P>
#ifdef QUARTIC_SIXTEEN_EMULATE
QUARTIC_SIXTEEN_EMULATE
#else
__global__ __launch_bounds__(128,4) void
#endif
sixteen_two_kernel(Pair* rows, const Turn* roots, const Pair* small, const U* phase) {
    __shared__ Pair scratch[2][side];
    const unsigned lane = threadIdx.x, row = threadIdx.y;
    const unsigned low = lane%8, high = lane/8;
    const int first = inner_row(blockIdx.x), other = inner_opposite(first);
    Pair* data = rows+3*length*blockIdx.y+(row ? other : first)*side;
    const U cosine = fft512_detail::cosine64(roots);
    const bool shift = row && first%side == side/2;
    Pair v[8];
    #pragma unroll
    for (unsigned j = 0; j < 8; ++j) v[j] = data[lane+64*j];
    // At u=256 the same bridge column serves both signs. Conjugating
    // the right input turns its missing w^(-n) into w^n.
    if (row) {
        #pragma unroll
        for (unsigned j = 0; j < 8; ++j) v[j] = conj<P>(v[j]);
    }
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

    const U* coefficients = phase+blockIdx.x*3*side+64*row+lane;
    #pragma unroll
    for (unsigned k = 0; k < 4; ++k) {
        const unsigned x = row+2*k;
        const unsigned slot = sixteen_detail::address(lane,x);
        const Pair left = scratch[0][slot], right = scratch[1][slot];
        v[k] = turn_product<false,P>(add<P>(left,right),lane*x,roots);
        v[k+4] = sixteen_detail::odd_product<false,P>(sub<P>(left,right),coefficients+384*k);
    }
    fft512_detail::four<P>(v[0],v[1],v[2],v[3]);
    fft512_detail::four<P>(v[4],v[5],v[6],v[7]);
    sixteen_detail::pre<false,P>(v,cosine,row);

    // Each lane reuses exactly the scratch slots it just consumed. Its
    // partner reads them, transforms and returns the result in place.
    sixteen_detail::exchange<false>(v,scratch[0],lane,row,row);
    __syncthreads();
    sixteen_detail::exchange<true>(v,scratch[0],lane,row,1-row);
    sixteen_detail::post<false,P>(v,roots,cosine,row);
    sixteen_detail::square_four<P>(v[0],v[4],v[2],v[6]);
    sixteen_detail::square_four<P>(v[1],v[5],v[3],v[7]);
    sixteen_detail::post<true,P>(v,roots,cosine,row);
    sixteen_detail::exchange<false>(v,scratch[0],lane,row,1-row);
    __syncthreads();
    sixteen_detail::exchange<true>(v,scratch[0],lane,row,row);

    sixteen_detail::pre<true,P>(v,cosine,row);
    fft512_detail::four<P>(v[0],v[1],v[2],v[3]);
    fft512_detail::four<P>(v[4],v[5],v[6],v[7]);
    #pragma unroll
    for (unsigned k = 0; k < 4; ++k) {
        const unsigned x = row+2*k;
        const unsigned slot = sixteen_detail::address(lane,x);
        const unsigned reversed = (4-k)%4;
        Pair even = turn_product<true,P>(v[reversed],lane*x,roots);
        Pair odd = sixteen_detail::odd_product<true,P>(v[reversed+4],coefficients+384*k);
        scratch[0][slot] = add<P>(even,odd);
        scratch[1][slot] = sub<P>(even,odd);
    }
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
        if (row) {
            #pragma unroll
            for (unsigned j = 0; j < 8; ++j) v[j] = conj<P>(v[j]);
        }
        if (shift) {
            #pragma unroll
            for (unsigned j = 0; j < 8; ++j) v[j] = mul<P>(v[j],small[lane+64*j]);
        }
        #pragma unroll
        for (unsigned j = 0; j < 8; ++j) data[lane+64*j] = v[j];
    }
}
#endif
