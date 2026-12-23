"""Check the host/device butterfly bodies against direct sums and a separate full NTT."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_ordinary import constants
from gfn_discovery_shift_launch import CLANG, HOST, RUNTIME
from gfn_dither_columns_ptx import kernel_bodies


SOURCE = "gfn_discovery_ordinary_ntt.cuh"
CONSTANTS = "gfn_discovery_ordinary_constants.h"
ROOT = Path(__file__).resolve().parent


CHECK = r"""
#include "gfn_discovery_ordinary_ntt.cuh"
#include "gfn_dither_ntt.h"
#include <cassert>
#include <cstdio>
#include <random>
#include <vector>
using namespace ordinary_ntt::detail;
using Image = std::vector<U>;

template<U N>
Image transform(const Roots<N>& roots, Image data, bool check_spectrum=false) {
    const auto input = check_spectrum ? data : Image{};
    for (U i = 0; i < N/2; ++i) roots.template twist<false>(data.data(), i);
    for (U half = N/2; half; half /= 2)
        for (U i = 0; i < N/2; ++i) roots.template butterfly<false>(data.data(), half, i);
    if (check_spectrum) {
        for (U i = 0; i < N; ++i) {
            U frequency = 0;
            for (U bit = 1; bit < N; bit *= 2) frequency = 2*frequency+bool(i & bit);
            const W root = power(roots.psi.value, 2*frequency+1, roots.q);
            W value = 0;
            for (U j = N; j; --j) value = (value*root+input[j-1])%roots.q;
            assert(data[i] == value);
        }
    }
    for (U& x : data) roots.square_value(x);
    for (U half = 1; half < N; half *= 2)
        for (U i = 0; i < N/2; ++i) roots.template butterfly<true>(data.data(), half, i);
    for (U i = 0; i < N/2; ++i) roots.template twist<true>(data.data(), i);
    return data;
}

Image direct(const Image& input, U q) {
    const U n = U(input.size());
    Image result(n);
    for (U i = 0; i < n; ++i) {
        for (U j = 0; j < n; ++j) {
            const W x = W(input[i])*input[j]%q;
            U& digit = result[(i+j)%n];
            digit = U((digit+(i+j < n ? x : q-x))%q);
        }
    }
    return result;
}

template<U N>
void short_checks(U q, std::mt19937& rng) {
    Roots<N> roots{};
    roots.prepare(q);
    Image dense(N), seam(N);
    for (auto& x : dense) x = rng()%q;
    seam[0] = 1;
    seam[N-1] = q-1;
    for (const auto& input : {Image(N), Image(N, q-1), dense, seam}) {
        const auto actual = transform(roots, input, true);
        assert(actual == direct(input, q));
        assert(transform(roots, actual) == direct(actual, q));
    }
    const auto expected = direct(dense, q);
    roots.inverse_odd = Factor::make(0, q);
    assert(transform(roots, dense) != expected);
    if constexpr (N > 2) {
        roots.prepare(q);
        roots.cyclic[N/2+1] = Factor::make(0, q);
        assert(transform(roots, dense) != expected);
    }
}

int main() {
    std::mt19937 rng(202612212u);
    for (U q : ordinary_constants::primes) {
        short_checks<2>(q, rng);
        short_checks<8>(q, rng);
        short_checks<32>(q, rng);
        short_checks<128>(q, rng);
    }
    std::puts("12 fields, 192 direct spectra, 384 short squares, 84 detected faults");
    constexpr U n = ordinary_constants::length;
    static_assert(n == 1u << 21);
    const U q = ordinary_constants::primes[0];
    auto roots = std::make_unique<Roots<n>>();
    roots->prepare(q);
    Image data(n);
    for (U& x : data) x = rng()%q;
    const auto actual = transform(*roots, data);
    dither_ntt::square(data.data(), q, 21);
    assert(actual == data);
    std::printf("Full plane q=%u checked %u canonical residues\n", q, n);
}
"""


def check(folder):
    (folder/SOURCE).write_text((ROOT/SOURCE).read_text())
    (folder/CONSTANTS).write_text(constants())
    (folder/"cuda_runtime.h").write_text(RUNTIME+HOST)
    unit = f"""
#include "{SOURCE}"
void test(unsigned* data) {{
    ordinary_ntt::init();
    ordinary_ntt::square(data);
    ordinary_ntt::release();
}}
"""
    run([CLANG, "-std=c++17", "-I", folder, "-x", "cuda", "--cuda-gpu-arch=sm_75",
         "-nocudainc", "-nocudalib", "-fsyntax-only", "-"],
        input=unit, text=True, check=True, timeout=15)
    kernels = list(kernel_bodies(folder, unit))
    assert len(kernels) == 5
    print("sm_75 host/device syntax and PTX bodies", len(kernels), flush=True)
    exe = folder/"ordinary"
    run(["/usr/bin/clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, "-I", ROOT,
         "-x", "c++", "-", "-o", exe], input=CHECK, text=True, check=True, timeout=15)
    run([exe], check=True, timeout=15)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable ordinary transform checks")
    with TemporaryDirectory() as temp:
        check(Path(temp))
