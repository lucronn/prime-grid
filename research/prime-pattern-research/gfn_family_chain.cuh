// Map each 128 consecutive coefficients to one lane. The physical column
// packs four adjacent middle registers into one 16-byte access.
namespace chain {
using direct::S;
using direct::U;
constexpr U plane = 1u << 14;
constexpr U stride = 11*plane;

DIRECT_STEP U slot(U owner) {
    return (owner & ~7u) | ((owner&1u)<<2) | ((owner>>1)&3u);
}

DIRECT_STEP U work_index(U i) {
    return (i&127u)*stride + slot(i>>7);
}

DIRECT_STEP U auxiliary(U i) {
    return (i&127u)*plane + (i>>7);
}

DIRECT_STEP U ordinary(U i) {
    return ((i>>5)&127u)*stride + ((i>>7)&~31u) + (i&31u);
}

struct History {
    S words[6];
    S slope;
};

template<int A>
DIRECT_STEP void step(U* work, const uint16_t* draws, const uint8_t* parity,
                      uint8_t* next, U owner, U phase, History& state) {
    // Phases 128, 129 read the preceding lane's last two inputs. These
    // inverse coefficients stay in place until ordinary phases 126, 127.
    const bool seed = phase >= 128;
    const U source = seed ? (owner-1)&(plane-1) : owner;
    const U t = seed ? phase-2 : phase;
    const U index = t*plane+source;
    U* current = work+t*stride+slot(source);
    const auto x = direct::recover<A>(current,plane,parity,index);
    if (phase!=128) {
        auto projection = direct::project<A>(x,state.words,draws[index]);
        if (!seed) next[index] = direct::emit<A>(projection,state.slope,current,plane);
        state.slope = projection.h;
    }
    #pragma unroll
    for (int j=0; j<6; ++j) state.words[j] = x.sent[j];
    // Compute the predecessor slope before crossing the negacyclic seam.
    if (phase==129 && owner==0) {
        #pragma unroll
        for (int j=0; j<6; ++j) state.words[j] = S(0u-U(state.words[j]));
        state.slope = S(0u-U(state.slope));
    }
}
} // namespace chain
