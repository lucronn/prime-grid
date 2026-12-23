"""Adapt the packed six-field benchmark to search-list radices."""

from gfn_clipped_carry import columns
from gfn_doubled_carry import STARTS
from gfn_five_sources import _replace
from gfn_rectangle_carry import EXTRA
from gfn_symmetric_carry import HIGH, LOW, bias


def radix_header(d, shift):
    c = (d << shift)**2
    words = columns(bias(c), STARTS)
    parts = {f"bias{i}": x for i, x in zip(STARTS, words, strict=True)}
    for name, value, bits in (("radix", c, 48), ("half", c//2, 48),
                              ("regular", c+EXTRA, 32), ("lazy", c//2+EXTRA+1, 32)):
        parts[name+"Hi"], parts[name+"Lo"] = divmod(value, 1 << bits)
    parts["high32"], parts["low32"] = divmod(c, 1 << 32)
    assert 1 << 79 < c < 1 << 80 and max(parts.values()) < 1 << 63
    constants = [f"constexpr int64_t {key} = {x}LL;" for key, x in parts.items()]
    return f"""#pragma once
#include <stdint.h>
namespace quartet_radix {{
constexpr uint64_t D = {d}ULL;
constexpr uint64_t divisor = {c >> 16}ULL;
constexpr uint32_t delta = {c & 65535}u;
constexpr uint32_t reciprocal = {(1 << 111)//c}u;
{chr(10).join(constants)}
static_assert(QUARTET_ODD == D && PACKED_D == D && GFN_BASE_SHIFT == {shift},
              "mismatched grid radix");
}}
"""


DIVIDER = """
// Divide (r*2^28+x) by C. r is stored as 64 high bits and 16 low bits.
// The truncated reciprocal underestimates by at most one. The provisional
// remainder fits 80 bits, so the high subtraction can wrap modulo 2^64.
constexpr U mask16 = (1u << 16)-1;
constexpr U mask28 = (1u << 28)-1;
struct Remainder {
    W hi;
    U lo;
};

__device__ __forceinline__ U divide28(Remainder& r, U x) {
    constexpr W d = quartet_radix::divisor;
    constexpr U delta = quartet_radix::delta;
    const U estimate = __umulhi(U(r.hi >> 32),quartet_radix::reciprocal) >> 3;
    const I low = (I(r.lo) << 28)+x-I(estimate)*delta;
    const W high = (r.hi << 28)-W(estimate)*d+W(low >> 16);
    const U tail = U(low) & mask16;
    const bool fix = high>d || (high==d && tail>=delta);
    r.hi = fix ? high-d-U(tail<delta) : high;
    r.lo = fix ? (tail-delta)&mask16 : tail;
    return estimate+U(fix);
}

__device__ __forceinline__ U join28(I upper, I lower) {
    return ((U(upper) << 16) & mask28) | ((U(lower) >> 12) & mask16);
}

"""


SPLIT = """
    // The CRT limbs start at 0,16,44,72,100,128. Divide the actual
    // 184-bit biased integer, including the low 16 bits of both digits.
    Remainder r = {W(x5), (U(x4) >> 12) & mask16};
    const U q3 = divide28(r,join28(x4,x3));
    const U q2 = divide28(r,join28(x3,x2));
    const U q1 = divide28(r,join28(x2,x1));
    const U q0 = divide28(r,((U(x1) << 16) & mask28) | (U(x0) & mask16));
    Remainder s = {(W(q3) << 40) | (W(q2) << 12) | (q1 >> 16), q1 & mask16};
    const U last = divide28(s,q0);
    return {center_digit(r),center_digit(s),S(last)-(1<<24)};
"""


CENTER = """
__device__ __forceinline__ Digit center_digit(Remainder r) {
    return {((I(U(r.hi)) << 16) | r.lo)-quartet_radix::halfLo,
            S(I(r.hi >> 32)-quartet_radix::halfHi)};
}

"""


def carry(source, lazy):
    start = source.index("// Divide r*2^28+x by the packed square.")
    source = source[:start]+DIVIDER+source[source.index("struct Digit {", start):]
    source = _replace(source, "struct Split {", CENTER+"struct Split {")
    start = source.index("    W r = W(x5);")
    source = source[:start]+SPLIT+source[source.index("\n}", start):]
    if lazy:
        source = _replace(source, "    S excess;\n", "")
        source = _replace(source, "correction[lane] = c - parts.excess;", "correction[lane] = c;")
    return source.replace("D^2 * 2^16", "(D << GFN_BASE_SHIFT)^2").replace(
        "D^2*2^16", "(D << GFN_BASE_SHIFT)^2")


def validator(source):
    source = _replace(source, "constexpr Word square = quartet_radix::square;",
                      "constexpr Word d = quartet_radix::D;")
    source = _replace(source, "constexpr int shift = 16;", "constexpr int shift = 2*GFN_BASE_SHIFT;")
    source = _replace(source, "Wide(square) << shift", "(Wide(d)*d) << shift")
    source = _replace(source, "// B = 2^16 * D^2.", "// B = (D << GFN_BASE_SHIFT)^2.")
    source = _replace(source, "    Radix() {\n        powers[0] = square;",
                      """    mpz_class modulus;
    Radix() {
        powers[0] = d;
        powers[0] *= d;""")
    source = _replace(source, "powers[i-1]*powers[i-1];", """powers[i-1]*powers[i-1];
        modulus = (powers[depth] << (shift*length))+1;""")
    start = source.index("    // N = 1 + (D^2)^L R")
    end = source.index("\n};", start)
    return source[:start]+"""    bool divisible(const mpz_class& difference) const {
        return mpz_divisible_p(difference.get_mpz_t(), modulus.get_mpz_t()) != 0;
    }"""+source[end:]


def adapt(data, d, shift):
    """Replace the packed carry and validators without changing the supplied schedule."""
    if (type(d) is not int or type(shift) is not int or shift not in (1, 4, 7)
            or not LOW <= d << shift <= HIGH or d % 3 == 0):
        raise ValueError("expected a shift-one, shift-four or shift-seven base in the doubled strip")
    changes = {"quartet_radix.h": radix_header(d, shift),
               "quartet_validate.cpp": validator(data["quartet_validate.cpp"]),
               "quartet_lazy_validate.cpp": _replace(data["quartet_lazy_validate.cpp"],
                   "Integer(quartet_radix::square) << 16",
                   "(Integer(quartet_radix::D)*quartet_radix::D) << (2*GFN_BASE_SHIFT)")}
    for lazy, name in ((False, "quartet_carry.cuh"), (True, "quartet_lazy_carry.cuh")):
        changes[name] = carry(data[name], lazy)
    bench = _replace(data["quartet_bench.cu"], "B=D^2*2^16", "B=(D << GFN_BASE_SHIFT)^2")
    changes["quartet_bench.cu"] = _replace(
        bench, '"SCHEDULE %u %08X",quartet_radix::D,',
        '"SCHEDULE %llu %08X",static_cast<unsigned long long>(quartet_radix::D),')
    data.update(changes)
