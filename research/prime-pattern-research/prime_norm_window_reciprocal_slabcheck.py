"""Serialize actual Metal groups at their barriers and compare with direct sums."""

from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory


def translated_source():
    prefix = Path(__file__).with_name("prime_norm_window_reciprocal_")
    body = "\n".join(Path(f"{prefix}{part}.metal").read_text() for part in ("scalar", "slab"))
    body = body.replace("#include <metal_stdlib>", "").replace("using namespace metal;", "")
    body = re.sub(r"\s*\[\[.*?\]\]", "", body)
    body = re.sub(r"device (?:const )?(uint|long) \*(digits|slab|result)\b", r"Buffer<\1>& \2", body)
    body = re.sub(r"threadgroup uint (\w+)\[", r"static uint \1[", body)
    body = body.replace("threadgroup_barrier(mem_flags::mem_threadgroup);",
                        "co_await std::suspend_always{};")
    # Calls with internal barriers suspend their callers at the same fences.
    functions = r"slab(?:Exchange|Binary|MixedEight)"
    body = re.sub(rf"inline void ({functions})\b", r"Lane \1", body)
    body = body.replace("kernel void", "Lane")
    return re.sub(rf"(?m)^ +({functions}(?:<.*?>)?\(.*?\));$",
                  r"    for (Lane nested = \1; nested.step();) co_await std::suspend_always{};", body)


PREAMBLE = r"""
#include <cassert>
#include <coroutine>
#include <cstdio>
#include <cstdlib>
#include <initializer_list>

using uint = unsigned;
using ulong = unsigned long;
uint mulhi(uint x, uint y) { return ulong(x)*y >> 32; }
uint min(uint x, uint y) { return x < y ? x : y; }
uint power(ulong a, uint exponent, uint p) {
    ulong v = 1;
    for (a %= p; exponent; exponent >>= 1) {
        if (exponent & 1) v = v*a % p;
        a = a*a % p;
    }
    return v;
}

struct Lane {
    struct promise_type {
        Lane get_return_object() { return {std::coroutine_handle<promise_type>::from_promise(*this)}; }
        std::suspend_always initial_suspend() { return {}; }
        std::suspend_always final_suspend() noexcept { return {}; }
        void return_void() {}
        void unhandled_exception() { std::abort(); }
    };
    std::coroutine_handle<> frame;
    bool step() {
        frame.resume();
        if (!frame.done()) return true;
        frame.destroy();
        return false;
    }
};

template<class F> void dispatch(F start) {
    Lane lanes[1024];
    for (uint t = 0; t < 1024; ++t) lanes[t] = start(t);
    for (uint round = 0; ; ++round) {
        uint waiting = 0;
        for (uint i = 0; i < 1024; ++i) waiting += lanes[round%2 ? 1023-i : i].step();
        if (!waiting) break;
        assert(waiting == 1024);
    }
}

// Hold only one group's expected slice and reject accesses outside it.
enum Layout { Row, Width, Height };
template<class T> struct Buffer {
    Layout layout;
    uint group, height, size;
    T data[8*4096] = {};
    T& operator[](uint i) {
        assert(i < size);
        if (layout == Row) {
            assert((i%height)/8 == group);
            return data[(i/height)*8 + i%8];
        }
        uint u = i/(512*height) + 8*((i/8)%512);
        uint b = 8*((i/4096)%(height/8)) + i%8;
        if (layout == Width) {
            assert(b/8 == group);
            return data[u*8 + b%8];
        }
        assert(u%8 == group/128 && u/32 == group%128);
        return data[(u/8%4)*height + b];
    }
};

#define thread
#define device
#define threadgroup
#define constant
#define SCALAR_PRIME 2113929217u
"""


REFERENCE = r"""
void check(uint p, uint omega) {
    // The CPU harness sets the Metal compiler constants once per field.
    modulus = p;
    unity = (1ul << 32)%p;
    squaredUnit = ulong(unity)*unity%p;
    const uint h = slabHeight, n = h*4096;
    const uint rho = power(omega, h, p);
    uint table[12800], roots[4096];
    auto fill = [&](uint offset, uint count, uint step) {
        ulong v = unity;
        for (uint i = 0; i < count; ++i) {
            table[offset+i] = v;
            v = v*step%p;
        }
    };
    fill(0, 4096, rho);
    if (h == 4096) fill(4096, 4096, omega);
    else {
        fill(4096, h, power(omega, 4096, p));
        fill(8704, 4096, omega);
    }
    roots[0] = 1;
    for (uint i = 1; i < 4096; ++i) roots[i] = ulong(roots[i-1])*rho%p;
    ulong w = table[512], cube = table[1536], half = (p+1ul)/2;
    PRUNE_ALPHA = (w+cube)%p*half%p;
    PRUNE_BETA = (w+p-cube)%p*half%p;
#if defined(MATCHED_CENTER)
    const uint entry = power(unity, p-2, p), square = power(entry, 3, p);
#else
    const uint entry = unity, square = unity;
#endif
    for (uint group : {(slabDigits%h)/8, h/8-1}) {
        Buffer<long> digits{Row, group, h, slabDigits};
        Buffer<uint> slab{Width, group, h, n}, result{Row, group, h, n};
        for (uint b = 0; b < 8; ++b) {
            uint last = (slabDigits-1-8*group-b)/h;
            for (uint a : {0u, 1u, 63u, 511u, 512u, 1023u, 1536u, last}) {
                long value = (1l << (h == 4096 ? 40 : 35)) - a*127 - b*19;
                digits.data[a*8+b] = (a+b)%2 ? value : -value;
            }
        }
        dispatch([&](uint t){ return slabEnter(digits, slab, table, group, t); });
        dispatch([&](uint t){ return slabLeave(slab, result, table, group, t); });
        for (uint b = 0; b < 8; ++b) {
            uint last = (slabDigits-1-8*group-b)/h;
            for (uint u = 0; u < 4096; ++u) {
                long sum = 0;
                for (uint a : {0u, 1u, 63u, 511u, 512u, 1023u, 1536u, last}) {
                    long digit = digits.data[8*a+b];
                    sum += long(__int128(digit)*roots[(a*u)%4096]%p);
                }
                assert(slab.data[8*u+b] == ulong((sum%p+p)%p)*entry%p);
                long digit = digits.data[8*u+b];
                assert(result.data[8*u+b] == ulong((digit%p+p)%p)*4096%p*entry%p);
            }
        }
    }
    for (uint group : {0u, 401u, 1023u}) {
        Buffer<uint> slab{Height, group, h, n};
        uint want[4*4608] = {};
        for (uint lane = 0; lane < 4; ++lane) {
            uint u = group/128 + (group%128)*32 + 8*lane;
            auto digit = [&](uint b) { return p-1-37*u-167*b; };
            auto active = {0u, 1u, 63u, 511u, 512u, 1023u, 2048u, 3071u, h-2, h-1};
            for (uint b : active) {
                slab.data[h*lane+b] = ulong(digit(b))*entry%p;
                for (uint a : active) {
                    ulong term = ulong(digit(b))*digit(a)%p;
                    if (a+b >= h) term = term*roots[u]%p;
                    uint &v = want[h*lane+(a+b)%h];
                    v = (v + term*h%p*square%p)%p;
                }
            }
        }
        dispatch([&](uint t){ return slabSquare(slab, table, group, t); });
        for (uint i = 0; i < 4*h; ++i) assert(slab.data[i] == want[i]);
    }
    printf("height %u, prime %u, width entries %u, height entries %u\n", h, p, 16*4096, 12*h);
}
"""


def main():
    body = translated_source()
    code = [PREAMBLE]
    flags = ["PRUNE_PHASE", "PRUNE_OCTET", "MATCHED_CENTER", "SIXTEEN"]
    for mode, count in (("legacy", 0), ("pruned", 2), ("matched", 3), ("shorter", 4)):
        code.extend(f"#define {name} 1" for name in flags[:count])
        code.extend([f"namespace {mode} {{", "uint PRUNE_ALPHA, PRUNE_BETA;", body, REFERENCE, "}"])
        code.extend(f"#undef {name}" for name in flags[:count])
    code.append("int main() {")
    for mode in ("legacy", "pruned", "matched"):
        for p, w in ((2113929217, 1793004870), (2095054849, 719307430), (4076863489, 1893955809)):
            code.append(f"{mode}::check({p}u, {w}u);")
    for p, w in ((3942645761, 2005499580), (4076863489, 1717502447), (4194304001, 2580763344)):
        code.append(f"shorter::check({p}u, {w}u);")
    code.append("}")
    with TemporaryDirectory() as temp:
        exe = str(Path(temp)/"slabcheck")
        run(["clang++", "-std=c++20", "-O0", "-x", "c++", "-", "-o", exe],
            text=True, input="\n".join(code), check=True)
        run([exe], check=True)


if __name__ == "__main__":
    main()
