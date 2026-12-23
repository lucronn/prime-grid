// Signed parity planes <-> ordinary planes, with an independent reverse lift.
#pragma once
#include <cstdint>
#include "gfn_discovery_boundary_tables.h"

#if defined(__CUDACC__) || defined(__CUDA__)
#include <cuda_runtime.h>
#define BOUNDARY_FN __device__ __forceinline__
#define BOUNDARY_LOOP _Pragma("unroll")
#else
#define BOUNDARY_FN inline
#define BOUNDARY_LOOP
#endif

namespace boundary {
using I = long long;
using U = unsigned;
static_assert(sizeof(I)==8 && sizeof(U)==4 && (-1LL >> 1)==-1);

BOUNDARY_FN I word(U w) {
    return I(w)-(I(w>>31)<<32);
}

BOUNDARY_FN int mod(I x, int q) {
    const int r = int(x%q);
    return r<0 ? r+q : r;
}

BOUNDARY_FN int center(I x, int q) {
    const int r = mod(x,q);
    return r>=(q+1)/2 ? r-q : r;
}

template<int Count>
BOUNDARY_FN I dot(const int (&values)[Count], const int (&weights)[Count]) {
    I result = 0;
    BOUNDARY_LOOP
    for (int j=0; j<Count; ++j) result += I(values[j])*weights[j];
    return result;
}

struct Compact {
    int terms[6];
    int slope;
};

BOUNDARY_FN Compact lift(const Plan& p, const U* image, int n, int i) {
    Compact row;
    I correction = word(image[5*n+i])*p.correction[5];
    I sum = 1LL<<28;
    BOUNDARY_LOOP
    for (int j=0; j<5; ++j) {
        const int t = center(word(image[j*n+i])*p.factor[j],p.fields[j]);
        row.terms[j] = t;
        correction += I(t)*p.correction[j];
        sum += t>>1;
    }
    row.terms[5] = center(correction,p.fields[5]);
    row.slope = int(sum>>29);
    return row;
}

BOUNDARY_FN void publish(const Plan& p, const U* image, U* wide, int* carry, int n, int i) {
    Compact row = lift(p,image,n,i);
    const Compact prior = lift(p,image,n,i ? i-1 : n-1);
    const int incoming = (i ? 1 : -1)*(prior.terms[5]+prior.slope);
    carry[i] = row.terms[5]+row.slope;
    row.terms[5] = -row.slope;
    BOUNDARY_LOOP
    for (int j=0; j<12; ++j)
        wide[j*n+i] = mod(dot(row.terms,p.publish[j])+incoming,p.ordinary[j]);
}

struct Ordinary {
    int terms[7];
    int low;
};

BOUNDARY_FN Ordinary decode(const Plan& p, const Lift& basis, const U* wide,
                            int first, int n, int i) {
    Ordinary x;
    I estimate = 1LL<<45;
    BOUNDARY_LOOP
    for (int j=0; j<6; ++j) {
        const int t = center(I(wide[(first+j)*n+i])*basis.inverse[j],p.ordinary[first+j]);
        x.terms[j] = t;
        estimate += I(t)*basis.reciprocal[j];
    }
    x.terms[6] = -int(estimate>>46);
    x.low = mod(dot(x.terms,basis.low),2*p.d);
    return x;
}

BOUNDARY_FN void restore(const Plan& p, const U* wide, U* cold, uint8_t* bits, int* low,
                         int n, int i) {
    const Ordinary x = decode(p,p.forward,wide,0,n,i);
    const Ordinary next = decode(p,p.forward,wide,0,n,i+1==n ? 0 : i+1);
    const int v = center(x.low,p.d);
    const int following = (i+1==n ? -1 : 1)*center(next.low,p.d);
    low[i] = v;
    bits[i] = uint8_t((((x.low-v)/p.d)^following)&1);
    BOUNDARY_LOOP
    for (int j=0; j<11; ++j) {
        const int q = p.fields[j];
        const I value = dot(x.terms,p.forward.project[j])-v+I(following)*p.base_mod[j];
        const int digit = mod(value,q);
        const int factor = mod(I(p.divide[j])*p.scales[j],q);
        cold[j*n+i] = U(center(I(digit)*factor,q));
    }
}

// With an export witness c, require |x|<C and |(x-v)/d+Sc|<=C.
// For import allow the ordinary checker's C+2^24 digit range.
template<bool Cold>
BOUNDARY_FN bool in_range(const Plan& p, const Ordinary& x, int v, int c) {
    I lower = Cold ? (1<<24) : -1;
    I upper = -lower-1;
    I edge = -v-(c==p.d);
    BOUNDARY_LOOP
    for (int j=0; j<6; ++j) {
        const I column = dot(x.terms,p.reverse.columns[j]);
        lower = (lower+column+p.radix[j])>>30;
        upper = (upper+column-p.radix[j])>>30;
        edge = (edge+column)>>30;
    }
    if (!Cold && ((c==p.d && edge>=0) || (c==-p.d && edge<0))) return false;
    return lower>=0 && upper<0;
}

// Verify from the last six ordinary planes. Each low or carry witness
// is checked at its own position before the whole image may be accepted.
template<bool Cold>
BOUNDARY_FN bool valid(const Plan& p, const U* image, const uint8_t* bits, const U* wide,
                       const int* witness, int n, int i) {
    BOUNDARY_LOOP
    for (int j=0; j<12; ++j)
        if (wide[j*n+i]>=U(p.ordinary[j])) return false;
    const Ordinary x = decode(p,p.reverse,wide,6,n,i);
    BOUNDARY_LOOP
    for (int j=0; j<6; ++j)
        if (U(mod(dot(x.terms,p.reverse.mirror[j]),p.ordinary[j]))!=wide[j*n+i]) return false;

    I incoming, outgoing;
    if constexpr (Cold) {
        incoming = witness[i];
        outgoing = i+1==n ? -I(witness[0]) : witness[i+1];
        if (incoming!=center(x.low,p.d)) return false;
    } else {
        incoming = i ? witness[i-1] : -I(witness[n-1]);
        outgoing = witness[i];
    }
    if (incoming < -p.d || incoming > p.d || outgoing < -p.d || outgoing > p.d) return false;
    if ((x.low-incoming)%p.d || !in_range<Cold>(p,x,int(incoming),int(outgoing))) return false;
    const int parity = int(((x.low-incoming)/p.d+outgoing)&1);
    if (bits[i]!=parity) return false;
    BOUNDARY_LOOP
    for (int j=0; j<11; ++j) {
        const int q = p.fields[j];
        const I raw = word(image[j*n+i]);
        if (raw<=-q || raw>=q) return false;
        const I y = dot(x.terms,p.reverse.project[j])-incoming+outgoing*p.base_mod[j];
        if ((I(mod(y,q))*p.scales[j]-p.d*raw)%q) return false;
    }
    return true;
}

// Test the signs of 65536 e + draw C and 65536 e + (draw-65536) C
// in radix 2^30. Even a midpoint neighbor uses the same exact path.
BOUNDARY_FN int level(const Plan& p, const U* image, const uint16_t* draws, int n, int i) {
    const Compact row = lift(p,image,n,i);
    const int k = row.terms[5];
    if (k < -p.d-2 || k > p.d+2) return 2;
    const I m = I(k)*65536+I(draws[i])*p.d;
    I lower = 0, upper = 0;
    BOUNDARY_LOOP
    for (int j=0; j<6; ++j) {
        const I s = p.shifted[j][5];
        I column = m*s;
        BOUNDARY_LOOP
        for (int t=0; t<5; ++t) column += I(row.terms[t])*p.shifted[j][t];
        lower = (lower+column)>>30;
        upper = (upper+column-I(65536)*p.d*s)>>30;
    }
    return 1-int(lower<0)-int(upper<0);
}

BOUNDARY_FN bool redraw(const Plan& p, const U* image, const uint8_t* bits, const uint16_t* draws,
                        U* fresh, uint8_t* next, int n, int i) {
    const int h = level(p,image,draws,n,i);
    const int prior = level(p,image,draws,n,i ? i-1 : n-1);
    if ((draws[i]&7)!=4 || h==2 || prior==2) return false;
    const int incoming = i ? prior : -prior;
    next[i] = uint8_t(bits[i]^(incoming&1));
    BOUNDARY_LOOP
    for (int j=0; j<11; ++j) {
        const I delta = incoming-I(h)*p.base_mod[j];
        fresh[j*n+i] = U(center(word(image[j*n+i])+delta*p.scales[j],p.fields[j]));
    }
    return true;
}
} // namespace boundary
#undef BOUNDARY_FN
#undef BOUNDARY_LOOP
