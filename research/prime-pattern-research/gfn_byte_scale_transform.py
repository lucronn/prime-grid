"""Check the normalized octet square against a closed-form negacyclic convolution."""

from math import prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpz

import gfn_warp_floor as floor
from gfn_dither_device import initializer


FACTORS = (1, 3, 1, 1, 3, 1, 11, 5, 1, 3, 5)


def scales():
    fields = floor.quartet.FIELDS
    modulus = prod(fields)
    for q, b in zip(fields, FACTORS, strict=True):
        denominator = (floor.quartet.N // 8) * b * (modulus // q)
        square = (1 << 32) * pow(denominator, -1, q) % q
        root = int(fmpz(square).sqrtmod(q))
        yield min(root, q - root)


CHECK = r"""
#include <algorithm>
#include <cstdlib>

// Sum (i-a)*(m-1-i-a) over i=0,...,m-1. At n=2^21 even the
// undivided falling factorial n*(n-1)*(n-2) fits signed 64 bits.
int64_t ramp_square(int64_t m, int64_t a) {
    return m*a*(a+1-m) + m*(m-1)*(m-2)/6;
}

int main() {
    using namespace pair_transform;
    static_assert(size == (1<<21) && fields == 11);
    constexpr int offset = size/3;
    std::vector<U> data(size);
    std::vector<Bank> bank(1);
    int wrong = 0;
    for (int j=0; j<fields; ++j) {
        const int64_t q = primes[j];
        detail::make_roots(bank.data(),primes[j]);
        int64_t divisor = factors[j];
        for (int k=0; k<fields; ++k)
            if (k!=j) divisor = divisor*primes[k]%q;
        const int64_t lambda = roots_in[j];
        assert(0<lambda && 2*lambda<q);
        assert(lambda*lambda%q*divisor%q*(size/8)%q == (int64_t(1)<<32)%q);

        // Double the input scale once as a negative control. The transform
        // must then give four times the target at every coefficient.
        for (int factor=1; factor<=(j==0 ? 2 : 1); ++factor) {
            for (int i=0; i<size; ++i)
                data[i] = U((i-offset)*lambda*factor%q);
            replay(data.data(),bank.data());
            S peak = 0;
            for (int i=0; i<size; ++i) {
                const S word = S(data[i]);
                assert(-q<=word && word<=q);
                peak = std::max(peak,std::abs(word));
                // The negated wrap is an ordinary square of the reversed ramp.
                const int64_t c = ramp_square(i+1,offset)-ramp_square(size-1-i,size-1-offset);
                const int64_t expected = (c%q+q)%q;
                const int64_t actual = (word*divisor%q+q)%q;
                assert(actual == expected*factor*factor%q);
                wrong += actual!=expected;
            }
            if (factor==1)
                std::cout << "Field " << j << " lambda " << lambda << " max |t| " << peak << '\n';
        }
    }
    assert(wrong==size);
    std::cout << "Normalized words " << words << " wrong-scale mismatches " << wrong << '\n';
}
"""


def check(folder):
    # The interval harness uses the alternating floor layout for both directions.
    (folder/floor.rounded.LAYOUT).write_text(floor.layout(forward=True, inverse=True))
    (folder/floor.rounded.ARITHMETIC).write_text(floor.rounded.arithmetic())
    host = floor.vector.host_source(floor.octet.host_source())
    replay = host[:host.index("#ifdef DITHER_COMBINED")]
    constants = (f"constexpr int factors[] = {initializer(FACTORS)};\n"
                 f"constexpr int roots_in[] = {initializer(scales())};\n")
    binary = folder/"check"
    run([*floor.quartet.COMPILER, "-I", folder, "-I", floor.rounded.ROOT,
         "-x", "c++", "-", "-o", binary], cwd=folder, input=replay+constants+CHECK,
        text=True, check=True, timeout=40)
    run([binary], check=True, timeout=60)


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        check(Path(tmp))
