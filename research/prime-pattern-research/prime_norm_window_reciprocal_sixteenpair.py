"""Check both production encoders, scaled lifts, tile carries and GMP host together."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import prime_norm_window_reciprocal_sixteenmetal as compact
import prime_norm_window_reciprocal_stream as wide


# Use the actual signed word encoder and modular multiplication on every pair.
# The two unnormalized linear transforms contribute the final length factor.
# This replaces the transform only, keeping both input and output scales live.
FIELD = r"""
void square(const std::vector<int64_t>& row, uint length, uint *result) {
    const uint n = row.size();
    std::vector<uint> x(n);
    for (uint i = 0; i < n; ++i) x[i] = encodeDigit(row[i]);
    std::fill_n(result, 2*n-1, 0u);
    for (uint i = 0; i < n; ++i) {
        for (uint j = 0; j < n; ++j)
            result[i+j] = plusp(result[i+j], timesp(x[i], x[j]));
    }
    for (uint i = 0; i < 2*n-1; ++i)
        result[i] = uint(ulong(result[i])*length % modulus);
}
"""

PAIRED = r"""
static_assert(wide::scalarLiveCount == 18455155);
unsigned passed = 0;

template<unsigned R>
void replay(unsigned seed) {
    using Fixture = paired::input_detail::Fixture<R>;
    Fixture input(seed);
    for (bool narrow : {false, true}) {
        for (uint factor : {1, 3, 6}) {
            std::vector<int64_t> row = narrow ? input.shortRow : input.longRow;
            for (uint step = 1; step <= 2; ++step) {
                std::vector<uint> p(2*row.size()), q(p.size()), r(p.size());
                std::vector<long> result(row.size(), INT64_MAX);
                auto fields = narrow ? compactFields : wideFields;
                uint length = (narrow ? 16u : 18u) << 20;
                fields[0](row, length, p.data());
                fields[1](row, length, q.data());
                fields[2](row, length, r.data());
                if (narrow) {
                    compact::Args a{Fixture::m, 9, factor, 0, Fixture::groups};
                    long4 edge[23];
                    long taps[27];
                    std::copy(input.shortTaps.begin(), input.shortTaps.end(), taps);
                    auto words = input.table.data();
                    group(128, 5, [&](uint j) {
                        compact::streamSeams(p.data(), q.data(), r.data(), words,
                                             result.data(), a, taps, edge, j);
                    });
                    for (uint i = 0; i < a.groups; ++i)
                        group(256, 4, [&](uint j) {
                            compact::streamTiles(p.data(), q.data(), r.data(), words,
                                                 result.data(), a, taps, edge, j, i);
                        });
                } else {
                    wide::Args a{Fixture::n, 10, factor, 0, (Fixture::n+252)/253};
                    long4 edge[121];
                    long taps[10];
                    std::copy(input.longTaps.begin(), input.longTaps.end(), taps);
                    std::vector<long> digits(row.begin(), row.end());
                    group(128, 4, [&](uint j) {
                        wide::streamSeams(p.data(), q.data(), r.data(), digits.data(),
                                          a, taps, edge, j);
                    });
                    for (uint i = 0; i < a.groups; ++i)
                        group(256, 3, [&](uint j) {
                            wide::streamTiles(p.data(), q.data(), r.data(), digits.data(),
                                              result.data(), a, taps, edge, j, i);
                        });
                }
                std::copy(result.begin(), result.end(), row.begin());
                input.check(row.data(), narrow, factor, step);
                ++passed;
            }
        }
    }
}

int main() {
    for (uint seed : {360002079, 207800361}) {
        replay<4644>(seed);
        replay<10404>(seed);
        replay<20484>(seed);
        replay<24084>(seed);
    }
    assert(passed == 96);
    printf("paired host, field scale, table, lift, fold and GMP endpoints %u\n", passed);
}
"""


def source():
    scalar = Path(__file__).with_name("prime_norm_window_reciprocal_scalar.metal").read_text()
    scalar = scalar.split("using namespace metal;")[1].replace("constant uint ", "inline constexpr uint ")
    parts = ['#include "prime_norm_window_reciprocal_sixteeninput.hpp"', "#define MATCHED_CENTER 1",
             wide.HEADER, "using std::min;"]
    for p in sorted(set(wide.FIELDS) | set(compact.MODULI)):
        parts.extend([f"namespace field{p} {{", f"#define SCALAR_PRIME {p}u", scalar,
                      FIELD, "#undef SCALAR_PRIME", "}"])
    for name, module, primes in (("wide", wide, wide.FIELDS), ("compact", compact, compact.MODULI)):
        code = module.source()
        if not code.startswith(wide.HEADER) or not code.endswith(module.DRIVER):
            raise RuntimeError("Unexpected CPU kernel shim")
        body = code.removeprefix(wide.HEADER).removesuffix(module.DRIVER)
        fields = ", ".join(f"field{p}::square" for p in primes)
        parts.extend([f"namespace {name} {{", body, "}",
                      f"decltype(field{primes[0]}::square)* {name}Fields[] = {{{fields}}};"])
    return "\n".join(parts+[PAIRED])


if __name__ == "__main__":
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"paired"
        run(["clang++", "-std=c++20", "-O1", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", str(Path(__file__).parent),
             "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib", "-lgmp",
             "-xc++", "-", "-o", exe], input=source(), text=True, check=True)
        run([exe], check=True)
