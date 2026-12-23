// Validated export and exact comparisons for C^n+1 on one public field plan.
#pragma once
#include <cstdint>
#include <stdexcept>
#include "gfn_discovery_ordinary_constants.h"

#if defined(__CUDACC__) || defined(__CUDA__)
#include <cuda_runtime.h>
#define LINK_FN __device__ __forceinline__
#define LINK_TABLE static __device__ __constant__
#else
#define LINK_FN inline
#define LINK_TABLE inline constexpr
#endif

namespace family_link {
namespace plan = ordinary_constants;
using U = unsigned;
using I = long long;
constexpr int lanes = 256;
constexpr U mask = (1u << 30)-1;
static_assert(sizeof(U) == 4 && sizeof(I) == 8 && (-1LL >> 1) == -1);

struct Basis {
    U inverse[6], reciprocal[6], weight[7][6];
    int verify[6][7];
    U limit[6];
};

#include "gfn_family_link_tables.h"
#undef LINK_TABLE

struct Terms {
    int t[7];
};

struct Digit {
    U low[5];
    I high;

    // Called only after validating |digit| <= 3C/2.
    LINK_FN int head() const { return int(high*4096 + (low[4] >> 18)); }
};

template<U q>
LINK_FN U residue(I value) {
    const I rem = value % I(q);
    return U(rem < 0 ? rem+q : rem);
}

template<bool Compact, int J>
LINK_FN U read(const U* src, int n, bool& valid) {
    constexpr U q = Compact ? plan::fields[J] : plan::primes[J];
    const U raw = src[J*n];
    if constexpr (Compact) {
        const I signed_word = I(raw)-(I(raw >> 31) << 32);
        if (signed_word > -I(q) && signed_word < q)
            return U(signed_word < 0 ? signed_word+q : signed_word);
    } else if (raw < q) {
        return raw;
    }
    valid = false;
    return 0;
}

template<bool Compact, int J = 0>
LINK_FN I lift_terms(const Basis& b, const U* src, int n, Terms& a, bool& ok) {
    constexpr U q = Compact ? plan::fields[J] : plan::primes[J];
    U v = residue<q>(I(read<Compact,J>(src,n,ok))*b.inverse[J]);
    a.t[J] = int(v) - (v > q/2 ? int(q) : 0);
    I sum = I(a.t[J])*b.reciprocal[J];
    if constexpr (J < 5) sum += lift_terms<Compact,J+1>(b,src,n,a,ok);
    return sum;
}

LINK_FN I dot(const Terms& a, const int* weights) {
    I result = 0;
    #pragma unroll
    for (int j = 0; j < 7; ++j) result += I(a.t[j])*weights[j];
    return result;
}

template<bool Compact, int J = 6>
LINK_FN bool other_planes(const Basis& b, const U* src, int n, const Terms& a) {
    constexpr U q = Compact ? plan::fields[J] : plan::primes[J];
    bool ok = true;
    const U actual = read<Compact,J>(src,n,ok);
    ok &= actual == residue<q>(dot(a,b.verify[J-6]));
    if constexpr (J < (Compact ? 10 : 11)) ok &= other_planes<Compact,J+1>(b,src,n,a);
    return ok;
}

// Whether or not the image is valid, form an integer congruent on the
// first six planes. The exact range check below disambiguates the lift.
template<bool Compact>
LINK_FN bool decode(const U* src, int n, Terms& a, Digit& digit) {
    const auto& b = Compact ? small : wide;
    bool ok = true;
    const I sum = lift_terms<Compact>(b,src,n,a,ok);
    a.t[6] = -int((sum+(1LL << 39)) >> 40);
    ok &= other_planes<Compact>(b,src,n,a);
    I carry = 0, plus = 0, minus = 0;
    #pragma unroll
    for (int k = 0; k < 6; ++k) {
        I part = carry;
        #pragma unroll
        for (int j = 0; j < 7; ++j) part += I(a.t[j])*b.weight[j][k];
        const I bound = b.limit[k];
        if (k < 5) {
            const U v = U(part) & mask;
            digit.low[k] = v;
            carry = part >> 30;
            plus = (plus+bound+v) >> 30;
            minus = (minus+bound-v) >> 30;
        } else {
            digit.high = part;
            ok &= plus+bound+part >= 0 && minus+bound-part >= 0;
        }
    }
    return ok;
}

LINK_FN int nearest(int value) {
    const int magnitude = value < 0 ? -value : value;
    const int q = (magnitude+radix_head/2)/radix_head;
    return value < 0 ? -q : q;
}

struct Export {
    Terms a;
    int carry;
    LINK_FN U prepare(const U* input, const uint8_t* bits, int n, int i) {
        Digit x;
        bool ok = decode<true>(input+i,n,a,x);
        ok &= bits[i] == (x.low[0]&1u);
        carry = ok ? nearest(plan::multiplier*x.head()) : 0;
        return ok ? 0 : 1;
    }

    template<int J = 0>
    LINK_FN void write(U* out, int n, int incoming) const {
        const auto& row = exports[J];
        const I z = dot(a,row) + I(carry)*row[7] + incoming;
        out[J*n] = residue<plan::primes[J]>(z);
        if constexpr (J < 11) write<J+1>(out,n,incoming);
    }
};

struct Comparison {
    Digit x, y;
    int carry;
    LINK_FN U prepare(const U* left, const U* right, int n, int i) {
        Terms a;
        bool ok = decode<false>(left+i,n,a,x);
        if (right) ok &= decode<false>(right+i,n,a,y);
        else y = {};
        carry = ok ? nearest(x.head()-y.head()) : 0;
        return ok ? 0 : 2;
    }

    LINK_FN U check(int incoming) const {
        I v = incoming;
        U nonzero = 0;
        #pragma unroll
        for (int k = 0; k < 5; ++k) {
            v += I(x.low[k])-y.low[k]-I(carry)*small.limit[k];
            nonzero |= U(v) & mask;
            v >>= 30;
        }
        v += x.high-y.high-I(carry)*small.limit[5];
        return (v || nonzero) ? 4 : 0;
    }
};

#if defined(__CUDACC__) || defined(__CUDA__)
// Lane 0 supplies the previous outgoing carry. At the seam it is negated.
constexpr int length = plan::length;
constexpr int blocks = (length+lanes-2)/(lanes-1);

__global__ void convert_kernel(U* out, const U* src, const uint8_t* bits, U* status) {
    __shared__ int prior[lanes];
    const int lane = threadIdx.x;
    const int i = int(blockIdx.x)*(lanes-1)+lane-1;
    Export work{};
    if (i < length && work.prepare(src,bits,length,i < 0 ? length-1 : i))
        atomicOr(status,1u);
    prior[lane] = i < 0 ? -work.carry : work.carry;
    __syncthreads();
    if (lane && i < length) work.write(out+i,length,prior[lane-1]);
}

__global__ void compare_kernel(const U* left, const U* right, U* status) {
    __shared__ int prior[lanes];
    const int lane = threadIdx.x;
    const int i = int(blockIdx.x)*(lanes-1)+lane-1;
    Comparison work{};
    U outcome = 0;
    if (i < length) outcome = work.prepare(left,right,length,i < 0 ? length-1 : i);
    prior[lane] = i < 0 ? -work.carry : work.carry;
    __syncthreads();
    if (lane && i < length) outcome |= work.check(prior[lane-1]);
    if (outcome) atomicOr(status,outcome);
}

inline void checked(cudaError_t result) {
    if (result != cudaSuccess) throw std::runtime_error(cudaGetErrorString(result));
}

struct Status {
    U* device = nullptr;
    Status() { checked(cudaMalloc(reinterpret_cast<void**>(&device),sizeof(U))); }
    Status(const Status&) = delete;
    Status& operator=(const Status&) = delete;
    ~Status() { if (device) cudaFree(device); }

    U read_back() {
        checked(cudaGetLastError());
        U result = 0;
        checked(cudaMemcpy(&result,device,sizeof(U),cudaMemcpyDeviceToHost));
        const auto error = cudaFree(device);
        device = nullptr;
        checked(error);
        return result;
    }
};

inline bool overlaps(const void* a, size_t left, const void* b, size_t right) {
    auto x = reinterpret_cast<uintptr_t>(a), y = reinterpret_cast<uintptr_t>(b);
    return x <= y ? y-x < left : x-y < right;
}

inline void convert(U* out, const U* compact, const uint8_t* bits) {
    constexpr size_t output = 12*length*sizeof(U), input = 11*length*sizeof(U);
    if (!out || !compact || !bits || overlaps(out,output,compact,input)
        || overlaps(compact,input,bits,length) || overlaps(out,output,bits,length))
        throw std::invalid_argument("compact buffer shape");
    Status status;
    checked(cudaMemset(status.device,0,sizeof(U)));
    convert_kernel<<<blocks,lanes>>>(out,compact,bits,status.device);
    if (status.read_back()) throw std::runtime_error("invalid compact image");
}

inline bool same(const U* left, const U* right) {
    constexpr size_t bytes = 12*length*sizeof(U);
    if (!left || (right && overlaps(left,bytes,right,bytes)))
        throw std::invalid_argument("ordinary buffer shape");
    Status status;
    checked(cudaMemset(status.device,0,sizeof(U)));
    compare_kernel<<<blocks,lanes>>>(left,right,status.device);
    const U result = status.read_back();
    if (result & ~4u) throw std::runtime_error("invalid ordinary image");
    return result == 0;
}
#else
inline U convert_host(U* out, const U* src, const uint8_t* bits, int n) {
    Export work;
    U status = work.prepare(src,bits,n,n-1);
    int incoming = -work.carry;
    for (int i = 0; i < n; ++i) {
        status |= work.prepare(src,bits,n,i);
        work.write(out+i,n,incoming);
        incoming = work.carry;
    }
    return status;
}

inline U compare_host(const U* left, const U* right, int n) {
    Comparison work;
    U status = work.prepare(left,right,n,n-1);
    int incoming = -work.carry;
    for (int i = 0; i < n; ++i) {
        status |= work.prepare(left,right,n,i);
        status |= work.check(incoming);
        incoming = work.carry;
    }
    return status;
}
#endif
} // namespace family_link
#undef LINK_FN
