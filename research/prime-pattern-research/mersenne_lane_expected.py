"""Independent physical-buffer SHA-256s for the 10M, eight-way M19 replay."""

from hashlib import sha256
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


PAIRS = 655_360
BATCH = 8_192
PLANES = ("input", "inverse", "next")
REGISTERS = ("digits", "outgoing", "base_digits", "base_outgoing")

# Count the ordinary convolution of two phase intervals. This reference needs
# neither a transform nor a correction decoder. Only the three short planes
# remain live when the next batch of full-length registers is produced.
SOURCE = r"""
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

using Wide = __int128_t;
using Word = std::int64_t;
using Residue = std::uint32_t;

constexpr int n = 10 << 20, p = 371326717, r = p % n, fold = 8;
constexpr int pairs = n / (2 * fold), length = pairs / 5;
constexpr Word m19 = (1 << 19) - 1, m31 = (1LL << 31) - 1, m61 = (1LL << 61) - 1;
constexpr Word half = 1LL << (p/n - 1), small = half + (1 << 25) - 1;
static_assert(pairs == EXPECTED_PAIRS && pairs % BATCH == 0);
static Residue input[2*pairs], inverse[2*pairs], next_plane[2*pairs];

// Count u+v=s with 0<=u<a, 0<=v<b.
static int count(int s, int a, int b) {
    const int start = s < b ? 0 : s-b+1;
    const int end = s < a ? s+1 : a;
    return end > start ? end-start : 0;
}

static Wide diagonal(int s) {
    // The unperturbed input magnitude is small + half * [phase < r].
    return Wide(small)*small*count(s,n,n)
         + Wide(2)*small*half*count(s,r,n)
         + Wide(half)*half*count(s,r,r);
}

static void accumulate(Residue& out, Wide value, Word weight) {
    const Word sum = out + Word(value % m19)*weight;
    out = (sum % m19 + m19) % m19;
}

static Wide baseline(Wide c) {
    const Word a = c % m31;
    Wide t = ((c % m61 - a) * ((1LL << 31) + 1)) % m61;
    if (t > m61/2) t -= m61;
    if (t < -m61/2) t += m61;
    return t*m31 + a;
}

static Word balanced(Wide value, int bits, Word& carry) {
    value += carry;
    const Wide size = Wide(1) << bits;
    carry = (value + size/2) >> bits;
    const Word digit = value - Wide(carry)*size;
    assert(-size/2 <= digit && digit < size/2);
    return digit;
}

template<class T, int size>
static void emit(const T (&words)[size]) {
    if (std::fwrite(words, sizeof(T), size, stdout) != size) std::abort();
}

int main() {
    Word digits[2*BATCH], outgoing[BATCH], base_digits[2*BATCH], base_outgoing[BATCH];
    for (int t = 0; t < fold; ++t) {
        for (int start = 0; start < pairs; start += BATCH) {
            for (int b = 0; b < BATCH; ++b) {
                const int a = start+b, column = a % length;
                const int j = column + length * (3 * (a/length + 5 - column%5) % 5);
                assert(j%5 * length + j%length == a);
                outgoing[b] = base_outgoing[b] = 0;
                for (int s = 0; s < 2; ++s) {
                    const int k = 2*(j + t*pairs) + s;
                    const int f = (n - Word(k)*p % n) % n;
                    const int bits = p/n + (f < r);
                    const Word unperturbed = -(small + half*(f < r));
                    const Word x = unperturbed + (k == 0);
                    // Wrapped phase sums acquire a factor of two. The extra
                    // unit at index zero contributes 2*x_original + delta.
                    const Wide c = diagonal(f) + 2*diagonal(f+n) + 2*unperturbed + (k == 0);
                    const Word weight = 1LL << ((10*f) % 19);
                    digits[2*b+s] = balanced(c, bits, outgoing[b]);
                    base_digits[2*b+s] = balanced(baseline(c), bits, base_outgoing[b]);
                    accumulate(input[2*a+s], x, weight);
                    accumulate(inverse[2*a+s], c, weight);
                    accumulate(next_plane[2*a+s], digits[2*b+s], weight);
                }
            }
            emit(digits);
            emit(outgoing);
            emit(base_digits);
            emit(base_outgoing);
        }
    }
    emit(input);
    emit(inverse);
    emit(next_plane);
}
"""


def expected():
    if sys.byteorder != "little":
        raise RuntimeError("The benchmark stores little-endian buffers")
    hashes = {name: sha256() for name in (*PLANES, *REGISTERS)}
    with TemporaryDirectory() as directory:
        program = Path(directory) / "reference"
        command = ["clang++", "-std=c++20", "-O2", f"-DBATCH={BATCH}",
                   f"-DEXPECTED_PAIRS={PAIRS}", "-xc++", "-", "-o", program]
        subprocess.run(command, input=SOURCE, text=True, check=True)
        with subprocess.Popen([program], stdout=subprocess.PIPE) as child:
            def consume(name, size):
                data = child.stdout.read(size)
                if len(data) != size:
                    raise RuntimeError(f"Short reference stream for {name}")
                hashes[name].update(data)

            for _ in range(8 * PAIRS // BATCH):
                for name, width in zip(REGISTERS, (16, 8, 16, 8), strict=True):
                    consume(name, BATCH * width)
            for name in PLANES:
                consume(name, PAIRS * 8)
            if child.stdout.read(1) or child.wait():
                raise RuntimeError("Unexpected reference output or exit status")
    return {name: h.hexdigest() for name, h in hashes.items()}


if __name__ == "__main__":
    for name, digest in expected().items():
        print(name, digest)
