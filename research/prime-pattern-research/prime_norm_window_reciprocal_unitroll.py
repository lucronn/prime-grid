"""Replay the D=1 rolling Metal state directly against the dense Python fold."""

from pathlib import Path
from random import Random
import re
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpz_poly

from prime_norm_window_reciprocal_aligned import unit_fold
from prime_norm_window_reciprocal_sixteenfold import B, H, U, limbs, value
from prime_norm_window_reciprocal_sixteenjitter import Q, table
from prime_norm_window_reciprocal_sixteenmetal import MODULI, SCALES, source as streamed_source


CONSTRUCTORS = r"""
inline long4 make4(long x) { return {x, x, x, x}; }
inline long4 make4(long a, long b, long c, long d) { return {a, b, c, d}; }
"""


DRIVER = r"""
using Wide = __int128;

Word rawWord(long low, long mid, int high) {
    return {uint(low), uint(low >> 32) | (uint(mid) << 8),
            uint(mid >> 24) | (uint(high) << 16)};
}

void packing() {
    const long low[] = {0, B-1, 1, B-32768};
    const long mid[] = {0, B-1, 32767, 32768, B-32768};
    const int high[] = {-32768, 32767, -1, 0, 1};
    Roll state{};
    long u[9] = {B-1, 1, B-3, H, 5, H-1, 1, 111, B-1};
    long a[9]{}, b[9]{};
    long lastHigh = 0, lastOpposite = 0, pendingX = 0, pendingY = 0;
    uint count = 0;
    for (long l : low) for (long d : mid) for (int h : high) {
        ulong s = 0;
        Word x = rawWord(l, d, h), y = rawWord(B-1-l, B-1-d, -1-h), zero{};
        for (int t = 0; t < 3; ++t) {
            long expected = l+(t ? d : 0)+(t == 2 ? h : 0);
            assert(rollShort(s, x) == expected);
        }
        // Feed both extremal triplets into every history slot, across word boundaries.
        for (int t = 0; t < 12; ++t) {
            for (int j = 8; j; --j) {
                a[j] = a[j-1];
                b[j] = b[j-1];
            }
            a[0] = l+pendingX;
            b[0] = B-1-l+pendingY;
            pendingX = d+lastHigh;
            pendingY = B-1-d+lastOpposite;
            lastHigh = h;
            lastOpposite = -1-h;
            long4 pair = rollPair(state, x, zero, zero, y, u, 6, true);
            Wide f = -b[0], g = -a[0];
            for (int j = 0; j < 9; ++j) {
                f -= Wide(u[j])*a[j];
                g -= Wide(u[j])*b[j];
            }
            assert(pair.x+Wide(B)*pair.z == 6*f);
            assert(pair.y+Wide(B)*pair.w == 6*g);
            ++count;
        }
    }
    ulong carry = 0;
    long prevMid = 0, prevHigh = 0, olderHigh = 0, prevShift = 0;
    uint digits = 0;
    for (long lo : {-H, 0l, H-1}) for (long mid : {-H, 0l, H-1})
        for (long hi : {-1024l, -1l, 0l, 1l, 1024l}) for (long offset : {H/16, H, B-H/16}) {
            long t = lo+prevMid+olderHigh;
            long shift = (t+offset) >> 40;
            long x = rollDigit(carry, lo, mid+B*hi, offset);
            assert(x == t-B*shift+prevShift);
            prevShift = shift;
            olderHigh = prevHigh;
            prevHigh = hi;
            prevMid = mid;
            ++digits;
        }
    printf("packed pairs %u, carry cases %u, Roll bytes %zu\n", count, digits, sizeof(Roll));
}

int main() {
    packing();
    constexpr int cap = 512;
    uint planes[4*cap][3];
    long theta[2*cap], expected[2*cap], u[9];
    int width, rows;
    uint factor, cases = 0, digits = 0, lifts = 0, seams = 0;
    uint finalChanges = 0, middleChanges = 0;
    while (scanf("%d%d%u", &width, &rows, &factor) == 3) {
        const int m = width*rows;
        assert(m <= cap && m >= 32);
        for (long& t : u) assert(scanf("%ld", &t) == 1);
        for (int i = 0; i < 2*m; ++i) assert(scanf("%ld", theta+i) == 1);
        for (int i = 0; i < 2*m; ++i) assert(scanf("%ld", expected+i) == 1);
        for (int i = 0; i < 4*m-1; ++i)
            for (uint& z : planes[i]) assert(scanf("%u", &z) == 1);
        for (uint& z : planes[4*m-1]) z = 0;
        for (int strip = 32; strip <= width; strip *= 2) {
            bool wrote[cap]{};
            uint before = lifts;
            for (int start = width-strip; start >= 0; start -= strip)
                for (int a = rows-1; a >= 0; --a) {
                    Roll state{};
                    long4 edge[20];
                    const bool origin = start == 0 && a == 0;
                    for (int offset = -13; offset < strip; ++offset) {
                        int b = start+offset;
                        int row = (a+rows-(b < 0)) % rows;
                        int i = row*width+(b+width)%width;
                        Word raw[4]{};
                        for (int j = 0; j < 4; ++j) {
                            if (offset < -5 && (j == 1 || j == 2)) continue;
                            const uint *p = planes[j*m+i];
                            raw[j] = lift(p[0], p[1], p[2]);
                            ++lifts;
                        }
                        long4 pair = rollPair(state, raw[0], raw[1], raw[2], raw[3],
                                              u, factor, offset >= -3);
                        if (offset < -3) continue;
                        if (origin && offset >= 0 && offset < 20) pair += edge[offset];
                        const long lo = offset >= -1 ? theta[i] : H;
                        const long hi = offset >= -1 && i != m-1 ? theta[m+i] : H;
                        ulong lower = state.carry[0], upper = state.carry[1];
                        long x = rollDigit(state.carry[0], pair.x, pair.z, lo);
                        long y = rollDigit(state.carry[1], pair.y, pair.w, hi);
                        if (origin && offset == -1) {
                            middleChanges += x != rollDigit(lower, pair.x, pair.z, H);
                            finalChanges += y != rollDigit(upper, pair.y, pair.w, theta[2*m-1]);
                            ulong seed = state.carry[0];
                            long outgoing[12];
                            rollSeam(state, u, factor, outgoing, edge);
                            assert(state.carry[0] == 0 && state.carry[1] == seed);
                            for (auto v : state.shortenState) assert(v == 0);
                            for (auto v : state.high) assert(v == 0);
                            for (auto v : state.low) assert(v == 0);
                            ++seams;
                        }
                        if (offset < 0) continue;
                        assert(i == a*width+start+offset && !wrote[i]);
                        assert(expected[i] == x && expected[m+i] == y);
                        wrote[i] = true;
                        digits += 2;
                    }
                }
            for (int i = 0; i < m; ++i) assert(wrote[i]);
            assert(lifts-before == uint(4*m+36*m/strip));
            ++cases;
        }
    }
    assert(cases && cases == seams && middleChanges && finalChanges);
    printf("strips tested %u, lifts %u, digits %u, seams %u, sensitive middle %u, final %u\n",
           cases, lifts, digits, seams, middleChanges, finalChanges);
}
"""


def source():
    base = streamed_source().split("int main()")[0]
    metal = Path(__file__).with_suffix(".metal").read_text()
    body = re.search(r"(?ms)^struct Roll \{.*?^inline void rollSeam\(.*?^}", metal)
    assert body
    return base+CONSTRUCTORS+body.group()+DRIVER


def fixtures():
    rng = Random(166_133_760)
    for width, rows in ((64, 2), (128, 3), (256, 2)):
        m = width*rows
        theta = table(rng, m)
        for u in (3, 3+6*rng.randrange(2**357), U):
            row = [rng.randrange(1-B, B) for _ in range(2*m)]
            for factor in (1, 3, 6):
                raw = list(map(int, (fmpz_poly(row)**2).coeffs()))
                raw.extend([0]*(4*m-1-len(raw)))
                assert value(raw) == value(row)**2
                row = unit_fold(raw, m, u, factor, theta)
                yield (width, rows, factor), limbs(u, 9), theta, row, raw
        # Stress the full centered range and the sign tie in the last Garner digit.
        p, q, r = MODULI
        tie = p*q*(r//2)
        vals = (Q//2, tie-1, tie, tie+1, 0, 1, B**2, B**2-1)
        raw = [rng.choice(vals)*rng.choice((-1, 1)) for _ in range(4*m-1)]
        for end in range(width-1, len(raw), width):
            raw[end-1:end+1] = [Q//2, -(Q//2)]
        yield (width, rows, 6), limbs(U, 9), theta, unit_fold(raw, m, U, 6, theta), raw


def check():
    packets = []
    for header, taps, theta, expected, raw in fixtures():
        words = [*header, *taps, *theta, *expected]
        for x in raw:
            words.extend(x*s % p for s, p in zip(SCALES, MODULI))
        packets.append(" ".join(map(str, words)))
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"unitroll"
        run(["clang++", "-std=c++20", "-O1", "-Wall", "-Wextra", "-Werror",
             "-fsanitize=undefined", "-fno-sanitize-recover=all", "-xc++", "-", "-o", exe],
            input=source(), text=True, check=True)
        run([exe], input="\n".join(packets), text=True, check=True)
    print("dense reference rows", len(packets))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    check()
