// Appended inside the existing direct carry namespace. The six sent words
// are five signed inverse residues and their exceptional-row combination.
template<int A>
DIRECT_STEP First recover(const U* input, int stride, const uint8_t* parity, U index) {
    constexpr Plan plan = parameters<A>();
    First result;
    #pragma unroll
    for (int i=0; i<5; ++i) result.sent[i] = S(input[i*stride]);
    #pragma unroll
    for (int j=0; j<6; ++j) result.p[j] = S(input[(5+j)*stride]);
    const S left = result.sent[0]+result.sent[1];
    const S right = result.sent[2]+result.sent[3];
    const S slope = (left>>30)-(right>>30);
    result.sent[5] = S(U(left)-U(right)+U(result.sent[4])-U(slope)*U(plan.q[10]));
    result.beta = (~index&1u)&(parity[index/2]^parity[index/2+(1u<<20)]);
    return result;
}

template<int A>
DIRECT_STEP Projection project(const First& x, const S* previous, U draw) {
    constexpr Plan plan = parameters<A>();
    Projection result;
    S* v = result.terms;
    const W cross = W(I(previous[0])*previous[1])+W(I(previous[2])*previous[3]);
    #pragma unroll
    for (int j=0; j<5; ++j) {
        const W sum = dot<5,pair_first>(previous,plan.first[j],cross)+W(x.p[j]);
        v[j] = reduce(sum,plan.q[5+j]);
    }
    const W pivot = W(x.p[5])+W(I(x.sent[5])*plan.radix[0])+W(I(previous[5])*plan.radix[1]);
    v[5] = reduce(pivot,plan.q[10]);

    // Only the low 16 bits determine alpha. Use the full Y for the
    // quotient whenever the certified bound on M*delta exceeds INT_MAX.
    Sum y = 0;
    #pragma unroll
    for (int j=0; j<6; ++j) y += Sum(v[j])*Sum(plan.hi.weight[j]);
    const S alpha = S((U(y)+(U(x.beta)<<15))<<16)>>16;
    result.common = W(I(v[0])*v[1])+W(I(v[2])*v[3]);
    const W low = dot<4,pair_exit>(v,plan.lo,result.common)
        +W(I(v[4])*plan.lo.weight[4])+W(I(v[5])*plan.lo.weight[5]);
    const I extra = I(low+(W(draw)<<32))>>16;
    result.h = S(U(alpha)*U(plan.whole)+U((I(alpha)*plan.frac+extra)>>32));
    const U p = U(plan.q[10]);
    const U dh = U(plan.recip)*U(result.h);
    if constexpr (narrow) {
        v[6] = S(U(A)*(p*U(alpha)-U(y))-(dh<<15))>>15;
    } else {
        const S gamma = S((I(alpha)-I(y))>>15);
        v[6] = S(U(A)*(((p-1)>>15)*U(alpha)+U(gamma))-dh);
    }
    v[7] = x.beta;
    return result;
}

template<int A>
DIRECT_STEP uint8_t emit(Projection& x, S previous, U* output, int stride) {
    constexpr Plan plan = parameters<A>();
    const S* v = x.terms;
    const S out[] = {v[0],v[1],v[2],v[3],v[4],previous,v[6]};
    const W cross = W(I(v[4])*previous);
    #pragma unroll
    for (int j=0; j<5; ++j) {
        const W sum = dot<7,pair_exit>(out,plan.output[j],x.common+cross);
        output[j*stride] = U(reduce(sum,plan.q[j]));
    }
    #pragma unroll
    for (int j=0; j<6; ++j) {
        const Row& r = plan.output[j+5];
        W sum;
        if (pair_exit && j==4) {
            sum = paired<2>(out+4,r,cross);
        } else {
            sum = W(I(v[j])*r.weight[0])+W(I(previous)*r.weight[1]);
        }
        sum += W(I(x.h)*r.weight[2]);
        output[(j+5)*stride] = U(reduce(sum,plan.q[j+5]));
    }
    return uint8_t((v[7]^previous)&1);
}
} // namespace direct
#undef DIRECT_STEP
