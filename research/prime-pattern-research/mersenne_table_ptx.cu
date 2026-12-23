// Offline extraction for LLVM NVPTX. Launch geometry: 5120 lines x 128 threads.
// The CUDA toolkit is absent, so expose only the attributes used by this header.
#define __device__ __attribute__((device))
#define __forceinline__ inline __attribute__((always_inline))
#include "mersenne_table_native.cuh"

using table_native::Signed;
using table_native::Split;
using table_native::Unsigned;

// FFT3161, carryutil.cl: lowBits, xtract32 and the >=33-bit branches of
// carryStep(i96, i64*) and carryStep(i64, i64*). The final low carry fits i32.
__device__ __forceinline__ int balancedUpper(unsigned middle, unsigned bits) {
    int upper;
    asm("szext.clamp.s32 %0, %1, %2;" : "=r"(upper) : "r"(middle), "r"(bits));
    return upper;
}

__device__ __forceinline__ Split balancedHigh(unsigned bottom, Signed top, bool big) {
    const unsigned bits = 5 + big;
    const int upper = balancedUpper(unsigned(top), bits);
    const int high = int(top >> 32);
    unsigned carryLow;
    asm("shf.r.clamp.b32 %0, %1, %2, %3;"
        : "=r"(carryLow) : "r"(unsigned(top)), "r"(high), "r"(bits));
    const Signed carry = Signed((Unsigned(high >> bits) << 32) | carryLow);
    const Signed digit = Signed((Unsigned(upper) << 32) | bottom);
    return {digit, carry + (upper < 0)};
}

__device__ __forceinline__ Split balancedLow(Signed value, bool big) {
    const unsigned bits = 5 + big;
    const int top = int(value >> 32);
    const int upper = balancedUpper(unsigned(top), bits);
    const Signed digit = Signed((Unsigned(upper) << 32) | unsigned(value));
    return {digit, (top - upper) >> bits};
}

// Each pair starts just after the stock sloppy unsigned low split. The
// signed 96-bit high coefficient S already includes that split's carry.
// A disjoint incoming buffer stands in for the previous group's shuttle.
extern "C" __attribute__((global)) void carry_pairs(
    const Signed* __restrict__ low, const unsigned* __restrict__ bottom,
    const Signed* __restrict__ top, const unsigned* __restrict__ flags,
    const unsigned* __restrict__ table, const Signed* __restrict__ incoming,
    Signed* __restrict__ outgoing, Signed* __restrict__ lowDigits,
    Signed* __restrict__ highDigits, Signed* __restrict__ lowCarries) {
    const unsigned lane = __nvvm_read_ptx_sreg_tid_x();
    const unsigned line = __nvvm_read_ptx_sreg_ctaid_x();
    // Expose the launch bounds so x >> 9 is constant within each group
    // of four slots and LLVM can merge the four byte extractions.
    __builtin_assume(lane < 128 && line < 5120);
    const unsigned widths = flags[line*128 + lane];
    Signed u[8], high[8];

    #pragma unroll
    for (unsigned i = 0; i < 8; ++i) {
        const unsigned x = lane + 128*i;
        const unsigned pos = line*1024 + x;
        const bool big = (widths >> (2*i+1)) & 1;
        u[i] = low[pos];
        Split part;
        if constexpr (USE_TABLE) {
            const unsigned t = table_native::threshold(table, x, line, true);
            const Unsigned fullBottom = (Unsigned(top[pos]) << 32) | bottom[pos];
            part = table_native::split(fullBottom, top[pos], big, t);
        } else {
            part = balancedHigh(bottom[pos], top[pos], big);
        }
        high[i] = part.digit;
        outgoing[pos] = part.carry;
    }

    asm volatile("bar.sync 0;" ::: "memory");

    #pragma unroll
    for (unsigned i = 0; i < 8; ++i) {
        const unsigned x = lane + 128*i;
        const unsigned pos = line*1024 + x;
        const bool big = (widths >> (2*i)) & 1;
        const Signed value = u[i] + incoming[pos];
        Split part;
        if constexpr (USE_TABLE) {
            const unsigned t = table_native::threshold(table, x, line, false);
            part = table_native::splitLow(value, big, t);
        } else {
            part = balancedLow(value, big);
        }
        lowDigits[pos] = part.digit;
        lowCarries[pos] = part.carry;
        highDigits[pos] = high[i] + part.carry;
    }
}
