"""Replay the 16M Metal kernel bodies at reduced lengths on a single CPU."""

from pathlib import Path
from random import Random
import re
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpz_poly

from prime_norm_window_reciprocal_stream import HEADER
from prime_norm_window_reciprocal_sixteenfold import B, U, corrected_rows, limbs, value
from prime_norm_window_reciprocal_sixteenjitter import FIELDS, Q, S, recode, table


MODULI = sorted(FIELDS)
SCALES = [(1 << 24)*pow(2, -96, p) % p for p in MODULI]
MASK = 2**32-1


DRIVER = r"""
int main() {
    constexpr uint cap = 1024;
    uint p[4*cap+257]{}, q[4*cap+257]{}, r[4*cap+257]{}, words[8*34];
    long u[27], result[2*cap+1];
    long4 edge[23];
    Word raw[4*cap+2];
    uint m, factor;
    while (scanf("%u%u", &m, &factor) == 2) {
        assert(m >= 23 && m <= cap);
        Args a{m,9,factor,0,(m+255)/256};
        for (long& x : u) assert(scanf("%ld", &x) == 1);
        for (uint i = 0; i < 68*a.groups; ++i) assert(scanf("%u", words+i) == 1);
        uint live = 4*m+1;
        for (uint i = 0; i < live; ++i) {
            Word expected;
            assert(scanf("%u%u%u%u%u%u", p+i, q+i, r+i,
                         &expected.lo, &expected.mid, &expected.hi) == 6);
            verifyLift(p, q, r, raw, a, i);
            assert(raw[i].lo == expected.lo && raw[i].mid == expected.mid && raw[i].hi == expected.hi);
        }
        raw[live] = {31, 47, 59};
        verifyLift(p, q, r, raw, a, live);
        assert(raw[live].lo == 31 && raw[live].mid == 47 && raw[live].hi == 59);
        for (uint gid : {0u, 1u, 255u, 256u}) {
            uint i = live+gid;
            for (uint mask = 0; mask < 8; ++mask) {
                p[i] = mask & 1;
                q[i] = mask & 2;
                r[i] = mask & 4;
                atomic_uint failed = 0;
                scalarPadding(p, q, r, &failed, a, gid);
                assert(failed == (mask != 0));
            }
        }
        atomic_uint failed = 0;
        scalarPadding(nullptr, nullptr, nullptr, &failed, a, (1u << 24)-live);
        assert(!failed);
        for (uint i = 0; i <= 2*m; ++i) result[i] = INT64_MAX;
        group(128, 5, [&](uint j) { streamSeams(p,q,r,words,result,a,u,edge,j); });
        for (uint k = a.groups; k-- > 0; )
            group(256, 4, [&](uint j) { streamTiles(p,q,r,words,result,a,u,edge,j,k); });
        for (uint i = 0; i <= 2*m; ++i) printf("%ld%c", result[i], i == 2*m ? '\n' : ' ');
    }
    printf("shared %zu %zu\n",
           sizeof(Window<259>)+518*sizeof(Pieces)+68*sizeof(uint)+256*sizeof(int2),
           sizeof(Window<13>)+13*sizeof(long2)+15*sizeof(Pieces)+25*sizeof(long));
}
"""


def source():
    path = Path(__file__).with_name("prime_norm_window_reciprocal_sixteen.metal")
    code = path.read_text().split("using namespace metal;")[1]
    code = re.sub(r"\s*\[\[.*?\]\]", "", code)
    code = re.sub(r"^    threadgroup (.*;)$", r"    static \1", code, flags=re.MULTILINE)
    shim = """
#include <initializer_list>
using atomic_uint = uint;
#define atomic_store_explicit(dst, val, order) (*(dst) = (val))
"""
    return HEADER+shim+code+DRIVER


def packed(seed, m):
    # The first predecessor in the flat layout holds the final upper site.
    rng = Random(seed)
    groups = []
    for _ in range(2):
        for first in range(0, m, 256):
            s = rng.randrange(S)
            levels = [rng.randrange(16) for _ in range(min(m-first, 256))]
            groups.append((s, levels))
    for j, (s, levels) in enumerate(groups):
        previous, earlier = groups[j-1]
        padded = levels+[15]*(256-len(levels))
        for start in range(0, 256, 8):
            yield sum(padded[start+b] << (4*b) for b in range(8))
        yield s
        yield earlier[-1] << 24 | previous


def fixtures():
    rng = Random(164096423)
    for m in (23, 255, 256, 257, 511, 512, 513, 769):
        seed = rng.getrandbits(32)
        theta = table(Random(seed), m)
        layout = list(packed(seed, m))
        assert len(layout) == 68*((m+255)//256)
        length = 16*B**m
        for u in (3, U):
            taps = limbs(u, 9)+limbs(u*u-1, 18)
            modulus = length**2+u*length+1
            row = [rng.randrange(1-B, B) for _ in theta]+[rng.choice((-129, 128))]
            for factor in (6, 1, 3):
                raw = list(map(int, (fmpz_poly(row)**2).coeffs()))
                raw.extend([0]*(4*m+1-len(raw)))
                assert value(raw) == value(row)**2
                row = expected(raw, m, u, factor, theta, length, modulus)
                yield (m, factor), taps, layout, raw, row
        if m in (23, 257, 513):
            # Probe the exact centered lift near the tie on the third digit.
            limit = Q//2
            p, q, r = MODULI
            tie = p*q*(r//2)
            choices = [limit, limit-1, tie+1, tie, tie-1, 0, 1]
            raw = [rng.choice((-1, 1))*rng.choice(choices) for _ in range(4*m)]+[129**2]
            yield (m, 6), taps, layout, raw, expected(raw, m, u, 6, theta, length, modulus)


def expected(raw, m, u, factor, theta, length, modulus):
    assert max(map(abs, raw))*2 < Q
    y, _, top = corrected_rows(raw, m, u, factor)
    diag = [0]*(2*m+2)
    for i, coefficient in enumerate(y[:2*m]):
        high, low = divmod(coefficient+(B+1)*B//2, B**2)
        diag[i] += low % B-B//2
        diag[i+1] += low//B-B//2
        diag[i+2] += high
    _, row, _ = recode(diag[:-2], top, theta)
    assert (value(row)*length-factor*16**4*value(raw)) % modulus == 0
    return row


def check():
    records, answers = [], []
    count = 0
    for header, taps, layout, raw, answer in fixtures():
        words = [*header, *taps, *layout]
        for x in raw:
            words.extend(x*scale % p for p, scale in zip(MODULI, SCALES))
            words.extend((x >> shift) & MASK for shift in (0, 32, 64))
        records.append(" ".join(map(str, words)))
        answers.append(answer)
        count += len(raw)
    packet = "\n".join(records)
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"sixteen"
        run(["clang++", "-std=c++20", "-O1", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all", "-xc++", "-", "-o", exe],
            input=source(), text=True, check=True)
        result = run([exe], text=True, input=packet, capture_output=True)
        if result.returncode:
            raise RuntimeError(result.stderr)
    lines = result.stdout.splitlines()
    for line, answer in zip(lines[:-1], answers, strict=True):
        assert list(map(int, line.split())) == answer
    print("cases, lifts, digits, padding checks", len(answers), count, sum(map(len, answers)),
          len(answers)*33)
    print(lines[-1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    check()
