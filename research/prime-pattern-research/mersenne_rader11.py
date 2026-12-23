"""Opt-in GF61 radix-11 prototype with a signed reference and portable C++ checks."""

from array import array
from dataclasses import dataclass
from hashlib import sha256
from itertools import chain, combinations, product
from pathlib import Path
from random import Random
import re
import subprocess
from tempfile import TemporaryDirectory

from mersenne_winograd import M


STOCK = "8d25a62b50c496c877db5a271951132d7167f43369ffa9c63cbe619ef58b63ae"
ROOT = 2266698407988980144
ORDER = tuple(pow(3, i, 11) for i in range(5))
LIMIT = (1 << 64) - 1
CAP = M + 7


def patch(text: str, *, paired=False) -> str:
    """Replace only the pinned GF61 butterfly. Paired runs select -DRADER11=1."""
    if sha256(text.encode()).hexdigest() != STOCK:
        raise ValueError("expected the pinned, unmodified fft11.cl")
    start = text.index("// Radix-11 DFT", text.index("#if NTT_GF61"))
    end = text.rindex("#endif")
    gate = "RADER11 && " if paired else ""
    body = Path(__file__).with_suffix(".cl").read_text()
    return (text[:start] + f"#if {gate}FFT_TYPE == FFT3161 && PFA == 11 && MIDDLE == 11\n"
            + body + "#else\n" + text[start:end] + "#endif\n\n" + text[end:])


@dataclass(frozen=True)
class Rows:
    mean: int
    deviations: tuple[int, ...]
    bias: int


def coefficients(odd):
    """The pair matrices are symmetric, H[i,j] = h[(i+j) mod 5]."""
    half = pow(2, -1, M)
    sign = -1 if odd else 1
    h = [(pow(ROOT, -j, M) + sign*pow(ROOT, j, M))*half % M for j in ORDER]
    mean = sum(h)*pow(5, -1, M) % M
    deviations = tuple((v-mean+M//2) % M - M//2 for v in h)
    return Rows(mean, deviations, (21 if odd else 16)*(1 << 57)*M)


EVEN = coefficients(False)
ODD = coefficients(True)


def offsets(rows):
    """The unsigned implementation sends each edge from i to i+1 or i+2."""
    # The positive shift adds 3*M*abs(d) at the destination and subtracts
    # it at the source. Precompensate in units of M so the final row is
    # exactly the signed reference even if interim additions wrap.
    t = [rows.bias//M]*5
    for i in range(5):
        for step in (1, 2):
            j = (i+step) % 5
            correction = 3*abs(rows.deviations[(i+j) % 5])
            t[i] += correction
            t[j] -= correction
    return t


def bounds():
    """Verify the full 0..M+7 input range with integer interval bounds."""
    assert ROOT == pow(37, (M-1)//11, M) and pow(ROOT, 11, M) == 1
    assert sorted((*ORDER, *(11-j for j in ORDER))) == list(range(1, 11))
    # cmul in pfaMiddleIn and the final height fft8 before pfaMiddleOut
    # reduce each component with modM61. PFA_M2 is one for MIDDLE=11.
    assert CAP == M + (LIMIT >> 61)
    assert 6*CAP <= LIMIT and CAP+4*CAP <= LIMIT   # two folds of the even sums
    assert 3*(2*M-CAP)-2*M >= 0
    assert 3*(2*M+CAP)-2*M <= LIMIT              # first fold of odd differences
    assert CAP+2*(2*M+CAP) <= LIMIT              # second fold
    source = Path(__file__).with_suffix(".cl").read_text()
    coeffs = re.findall(r"const i64 d\d = odd \?\s*(-?\d+) :\s*(-?\d+);", source)
    factors = re.findall(r"r11start\(common, odd \? (\d+)u :\s*(\d+)u\)", source)
    for column, rows in enumerate((ODD, EVEN)):
        d = rows.deviations
        assert sum(d) == 0
        assert tuple(int(pair[column]) for pair in coeffs) == d
        assert [int(pair[column]) for pair in factors] == offsets(rows)
        assert all(0 <= t < 2*M for t in offsets(rows))
        assert CAP+rows.mean <= LIMIT and 8*rows.mean <= LIMIT
        assert 0 < 3*M-2*CAP and 3*M+2*CAP+max(map(abs, d)) <= LIMIT
        assert 8*max(map(abs, d)) < 1 << 63

        # All five x lie in an interval of width 2*CAP. Since sum(d)=0,
        # center that interval at zero to bound sum(d*x) by CAP*sum(|d|).
        # Adding the common term gives these exact conservative limits.
        excursion = CAP*sum(map(abs, d))
        lower = rows.bias-excursion
        upper = rows.bias+excursion+CAP*rows.mean+CAP
        assert 0 <= lower <= upper < 3*M*M and 8*upper < 1 << 128
        # Both scales yield (P & M) + (P >> 61) for the same raw P.
        assert M + (upper >> 61) < 4*M
        print("Odd" if rows == ODD else "Even", "raw bounds / M^2",
              f"{lower/M**2:.9f}", f"{upper/M**2:.9f}")
    assert 8*M <= LIMIT                          # final even +/- odd with bias


def fold(x):
    assert 0 <= x <= LIMIT
    return (x & M) + (x >> 61)


def signed_rows(x, rows, initial=0):
    """Independent signed edge formula using Python integers and lexicographic pairs."""
    total = fold(sum(x[:3]) - (2*M if rows == ODD else 0))
    total = fold(total+x[3]+x[4])
    # Hx_i = mean*sum(x) + sum_j d[i+j]*(x_j-x_i) since sum(d)=0.
    # The j=i term vanishes, and the reverse edge is the negative.
    accumulators = [rows.bias + initial + rows.mean*total]*5
    for i, j in combinations(range(5), 2):
        edge = rows.deviations[(i+j) % 5]*(x[j]-x[i])
        accumulators[i] += edge
        accumulators[j] -= edge
    assert all(0 <= a < 3*M*M for a in accumulators)
    return [(a & M) + (a >> 61) for a in accumulators], total


def signed_dft(x):
    even, total = signed_rows([x[j]+x[-j] for j in ORDER], EVEN, x[0])
    odd, _ = signed_rows([x[j]-x[-j]+2*M for j in ORDER], ODD)
    out = [fold(x[0]+total)] + [0]*10
    for j, a, b in zip(ORDER, even, odd):
        out[j] = fold(a+4*M-b)
        out[-j] = fold(a+b)
    return out


def examples():
    """Compare signed output to a direct DFT, then pack raw values for both lanes."""
    matrix = [[pow(ROOT, i*j, M) for j in range(11)] for i in range(11)]

    def check(x):
        expected = [sum(a*b for a, b in zip(row, x)) % M for row in matrix]
        actual = signed_dft(x)
        assert [v % M for v in actual] == expected
        return actual

    rng = Random(389151821)
    random_rows = (tuple(rng.randrange(CAP+1) for _ in range(11)) for _ in range(4096))
    cases = chain(product((0, CAP), repeat=11), random_rows)
    packet = array("Q")
    for real in cases:
        imag = next(cases)
        for pair in chain(zip(real, imag), zip(check(real), check(imag))):
            packet.extend(pair)
    assert packet.itemsize == 8 and len(packet) == 6144*22
    return packet.tobytes()


# Use the radix-5 Clang compatibility definitions before the plan-specific
# macros. The two functions below include the actual pinned PRPLL headers.
HOST = r"""
#define PFA 11
#define PFA_W61 2266698407988980144u
#define MIDDLE 11
#define HAS_PTX 0
#define CMUL61_ONE 1
#define FFT_TYPE 1
#define FFT3161 1
#define RE(a) (a).x
#define IM(a) (a).y
#include "cl/math.cl"
namespace stock {
#include "cl/fft11.cl"
}
namespace candidate {
#define RADER11 1
#include "candidate.cl"
}

int main() {
  static_assert(sizeof(GF61) == 16);
  GF61 original[11], modified[11], expected[11], input[11];
  for (unsigned row = 0; row < 6144; row += 2) {
    if (fread(input, sizeof(GF61), 11, stdin) != 11 ||
        fread(expected, sizeof(GF61), 11, stdin) != 11) return 1;
    for (int j = 0; j < 11; ++j) original[j] = modified[j] = input[j];
    stock::fft11(original);
    candidate::fft11(modified);
    for (int j = 0; j < 11; ++j) {
      for (int lane = 0; lane < 2; ++lane) {
        u64 a = original[j][lane], b = modified[j][lane];
        if (a > M61+7 || b > M61+7 || b != expected[j][lane] || a%M61 != b%M61) {
          fprintf(stderr, "DFT mismatch case %u frequency %d\n", row+lane, j);
          return 2;
        }
      }
    }
    candidate::fft11(modified);
    for (int j = 0; j < 11; ++j) {
      for (int lane = 0; lane < 2; ++lane) {
        unsigned __int128 value = input[j][lane];
        if (modified[(11-j)%11][lane]%M61 != (11*value)%M61) return 3;
      }
    }
  }
  return fgetc(stdin) == EOF ? 0 : 4;
}
"""


def host_check():
    from mersenne_native_build import PRPLL, REVISION
    from mersenne_winograd import HOST as compatibility

    if (PRPLL / "revision").read_text().strip() != REVISION:
        raise ValueError("unexpected PRPLL revision")
    src = PRPLL / "src"
    candidate = patch((src / "cl/fft11.cl").read_text(), paired=True)
    host = compatibility[:compatibility.index("#define PFA 5")] + HOST
    packet = examples()
    with TemporaryDirectory() as folder:
        (Path(folder) / "candidate.cl").write_text(candidate)
        for scaled in (0, 1):
            command = ["clang++", "-std=c++17", "-O1", "-Wno-unused-value",
                       f"-DCMUL61_K={scaled}", f"-DNO_INT128={1-scaled}",
                       "-I", src, "-xc++", "-", "-o", "check"]
            subprocess.run(command, cwd=folder, input=host, text=True, check=True, timeout=15)
            subprocess.run(["./check"], cwd=folder, input=packet, check=True, timeout=5)
            print(f"Q61X8={scaled} NO_INT128={1-scaled} passed 6,144 scalar DFT and inverse cases")


if __name__ == "__main__":
    bounds()
    host_check()
