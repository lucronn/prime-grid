"""Share a nonbinary fractional projection with the four-factor carry correction."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, prod
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

from gfn_aligned_carry import Aligned, D_MAX, GUARD_INT, T_BOUND, axes, paired
from gfn_aligned_kernel import (CARRY, KERNEL, PLAN, RUNTIME, compile_oracle, kernels,
                                source, specialization)
from gfn_dither import SPLIT, TABLE, dot, nearest, shift, square, value
from gfn_five_sources import _replace
from gfn_pair_envelope import COFACTORS, FIELDS, LARGE, Q, R, SMALL, montgomery
from gfn_pair_kernel import AXES, ROOT, signed_source, specialization as ordinary_plan


MIN_D = -(-SMALL//(4096*prod(FIELDS[:4])))


def bounds():
    mass = sum(T_BOUND)+7
    shared = sum(T_BOUND[:4])
    high = 64000*2**31
    biased = 15*high//2+mass+2
    error = Fraction(mass+2**28+2, 10953*2**30)+Fraction(biased+2**28, 2**61)
    assert biased < 2**50 and biased//2**28+1 < 2**31
    assert nearest(2**60, 10953*2**30) < 2**31 and error < Fraction(1, 800)
    assert MIN_D >= 2**25 and D_MAX < 2**27
    assert 2*max(T_BOUND) < 2**31 and mass*SPLIT < 2**63
    low = shared*2**28+3*mass*2**17+2**55
    assert low < 2**60
    assert low//SPLIT+64000*2**31+2 < 2**63
    numerator = D_MAX*(mass//2+64002)
    assert numerator < 2**59 and nearest(2**80, MIN_D) < 2**55
    tolerance = (Fraction(mass+shared, 2**55)+Fraction(1, 2**30)
                 +Fraction(1, MIN_D)+Fraction(numerator, 2**81))
    assert tolerance < Fraction(1, 2**19)
    print("Min d, lift argument error, low sum, division numerator, rounding error",
          MIN_D, float(error), low, numerator, float(tolerance))


def signed_high(x, y):
    """Independent 32-bit limb expansion of the signed high 64 bits."""
    x1, x0 = divmod(x, R)
    y1, y0 = divmod(y, R)
    middle = x1*y0+x0*y1+(x0*y0 >> 32)
    result = x1*y1+(middle >> 32)
    assert result == (x*y >> 64)
    return result


class SharedRound(Aligned):
    def __init__(self, group, d, a):
        super().__init__(group, d, a)
        self.m = 31-d.bit_length()
        self.unit = d << self.m
        assert 2**30 <= self.unit < 2**31
        self.scale_bits = self.m+24
        self.inverse = nearest(2**80, d)
        self.lift_shift = 28
        self.rise = [nearest(a*w*self.unit*SPLIT, self.radix**2) for w in (*COFACTORS, Q)]
        self.high = [nearest(v, SPLIT) for v in self.rise]
        self.slope = [(h, v-h*SPLIT) for h, v in zip(self.high, self.rise, strict=True)]
        self.reciprocal = nearest(2**60, self.high[-1])
        self.delta = [nearest((a*w-self.s*g) << self.scale_bits, 4096*self.s)
                      for w, g in zip((*COFACTORS, Q), self.g, strict=True)]
        assert all(v == 0 for j, v in enumerate(self.delta) if j not in group)
        # Supply the four nonzero weights to the shared generator in S-first order.
        self.fraction = [(v, 0) for v in self.delta]

    def adjustment(self, t, prev, draw):
        # The predecessor truncates before wrap negation in the compiled code.
        assert prev % SPLIT == 0
        correction = paired(t, self.r)
        low = dot(t, self.delta)+(self.a*sum(t) << (self.scale_bits-12))
        low += (draw*self.d) << (self.scale_bits-16)
        numerator = -correction+((low+prev) >> self.scale_bits)
        assert abs(numerator) < 2**59
        return signed_high(numerator, self.inverse) >> 16

    def projected_slope(self, t):
        return (dot(t, self.rise) >> 24) << 24


def bad_lift():
    plan = SharedRound((0, 1, 2, 9), 59547919, 3)
    inputs = [287509940, 514309954, 519065144, -55189343, 663158195, -607474815,
              637948180, 471328167, -874167909, 243323856, 868411484]
    t = [montgomery(v*w, q) for v, w, q in zip(inputs, plan.weights, FIELDS, strict=True)]
    assert t == [1099*q//2200 for q in FIELDS]
    x = dot(t, COFACTORS)-5*Q
    signs = sum((v < 0) << j for j, v in enumerate(inputs))
    assert abs(x) <= GUARD_INT and plan.scaled_lift(x, signs) == t+[-5]
    top = dot(t, plan.high[:-1])+plan.high[-1]//2
    wrong = ((top >> 24)*nearest(2**56, plan.high[-1])) >> 32
    assert wrong == 6
    print("Old and corrected lift at the guard", wrong, 5)


def exact_tie(*, anchor=False):
    if anchor:
        group = (0, 1, 8, 9)
        d = 8525*7658
    else:
        group = (0, 1, 4, 5)
        multiple = 4096*prod(FIELDS[j] for j in group)
        d = -(-SMALL//multiple)
        while gcd(d, 6) > 1:
            d += 1
    plan = SharedRound(group, d, 1)
    errors = []
    for sign in (1, -1):
        t = [0]*12
        t[2], t[3] = sign*d, -sign*d
        x = dot(t, (*COFACTORS, Q))
        mask = sum((t[j]*plan.weights[j] < 0) << j for j in (2, 3))
        assert abs(x) <= GUARD_INT and plan.scaled_lift(x, mask) == t
        assert x % plan.radix == 0
        z, _ = plan.split(t, plan.adjustment(t, 0, 0))
        errors.append(z-x//plan.radix)
    assert sorted(errors) == [-1, 0]
    print("Exact integer tie, d and deviations", d, errors)


def controls(*, even=False):
    rng = Random(20261221559)
    counts = Counter()
    for group in combinations(range(11), 4):
        multiple = 4096*prod(FIELDS[j] for j in group)
        lo, hi = -(-SMALL//multiple), LARGE//multiple
        required = 2 if even else 1
        while gcd(lo, 6) != required:
            lo += 1
        while gcd(hi, 6) != required:
            hi -= 1
        for d in (lo, hi):
            for a in (1, 3):
                plan = SharedRound(group, d, a)
                b = plan.radix
                points = [GUARD_INT, -GUARD_INT, 0, b, -b, b//2, -b//2, rng.randint(-GUARD_INT, GUARD_INT)]
                draws = [rng.randrange(TABLE), TABLE-1, 0, 0, 0, TABLE//2, TABLE//2, 1]
                ts = [plan.scaled_lift(x, rng.randrange(2048)) for x in points]
                previous = shift([plan.projected_slope(t) for t in ts])
                for i, (t, prev, draw) in enumerate(zip(ts, previous, draws, strict=True)):
                    kappa = plan.adjustment(t, prev, draw)
                    z, _ = plan.split(t, kappa)
                    prior = points[i-1] if i else -points[-1]
                    denom = b*b*TABLE
                    exact = a*(points[i]*b+prior)*TABLE+draw*b*b
                    err = (exact-z*denom) << 19
                    assert -denom < err < (denom << 19)+denom
                    counts["words"] += 1
                    counts["alternate floors"] += z != exact//denom
                # Include arbitrary signed source words even when no original
                # guarded convolution is known. Check the represented lift.
                raw = [rng.randint(-q, q) for q in FIELDS]
                words = [montgomery(v*w, q) for v, w, q in zip(raw, plan.weights, FIELDS, strict=True)]
                top = dot(words, plan.high[:-1])+plan.high[-1]//2
                words.append(-(((top >> 28)*plan.reciprocal) >> 32))
                x = dot(words, (*COFACTORS, Q))
                assert abs(x)*1000 < 505*Q
                kappa = plan.adjustment(words, 0, 0)
                z = dot(words, plan.whole)+kappa
                assert -b < (a*x-z*b)*2**19 < b*(2**19+1)
                counts["arbitrary"] += 1
    print("Fractional checks", counts)


def connected(*, grid=axes):
    rng = Random(20261221560)
    left, right = grid()
    steps = 0
    for i in (0, -1):
        _, a, x = left[i]
        _, b, y = right[i]
        plans = {v: SharedRound(tuple(sorted(a+b)), x*y, v) for v in (1, 3)}
        radix = plans[1].radix
        for length in (4, 16):
            for digits in ([-1]+[0]*(length-1), [radix//2]*length,
                           [rng.randrange(-radix//2, radix//2) for _ in range(length)]):
                target = value(digits, radix)
                draws = [rng.randrange(TABLE) for _ in digits]
                for a in (1, 3, 3, 1)*2:
                    plan = plans[a]
                    signs = [rng.randrange(2048) for _ in digits]
                    digits, _ = plan.replay(square(digits), signs, draws, Counter())
                    target = a*target**2 % (radix**length+1)
                    assert value(digits, radix) == target
                    steps += 1
    print("Connected transitions", steps)


FRACTION = """
    I sum = 0;
    #pragma unroll
    for (int j=0; j<12; j+=2) sum += I(x.t[j]+x.t[j+1]);
    const I lower = dot<Paired,4>(x.t,p.frac_hi,x.subtotal)
                  + Multiplier*sum*(I(1)<<(12+shift))
                  + I(draw)*(I(p.d)<<(8+shift));
    const I integral = ((lower>>24)+(i ? prev.hi : -prev.hi))>>shift;
    const I remainder = dot<Paired>(x.t,p.remainder,x.common);
    const I numerator = integral-remainder;
#if defined(__CUDA_ARCH__)
    I upper;
    asm("mul.hi.s64 %0, %1, %2;" : "=l"(upper) : "l"(numerator), "l"(inverse));
    const I small = upper>>16;
#else
    const I small = I((__int128(numerator)*inverse)>>80);
#endif
    const I h = small*p.d+remainder;
    const I correction = h*4096-Multiplier*sum;
"""


def compact_slope(code):
    """Truncate after the low dot, before exchanging and negating at wrap."""
    code = _replace(code, "hi[threads], lo[threads]", "hi[threads]")
    code = _replace(code, "    lo[lane] = slope.lo;\n", "")
    code = _replace(code, "{hi[previous],lo[previous]}", "{hi[previous],0}")
    return _replace(code, "return {top+x.t[11]*p.high_slope,dot<Paired>(x.t,p.slope_lo,x.common)};",
                    """const I lower = dot<Paired>(x.t,p.slope_lo,x.common);
    return {top+x.t[11]*p.high_slope+(lower>>24),0};""")


def kernel(plan):
    code = compact_slope(source(True, False))
    code = _replace(code, "(top+p.high_slope/2)>>24", "(top+p.high_slope/2)>>28")
    start = code.index("    const I high_part =")
    end = code.index("    Quotient result;", start)
    constants = f"    constexpr int shift = {plan.m};\n    constexpr I inverse = {plan.inverse}LL;\n"
    return code[:start]+constants+FRACTION+code[end:]


def vector_transfer(code, aligned, *, source_count=7):
    """Exchange the same lane records in aligned chunks of four, two or one."""
    assert 0 <= source_count <= 7
    names = [f"z[{j}]" for j in range(11)]
    if aligned:
        names += [f"source[{j}]" for j in range(source_count)]
    groups, tail = divmod(len(names), 4)
    pieces = [4]*groups+[2]*(tail//2)+[1]*(tail%2)
    stores, loads = [], []
    offset = 0
    for j, width in enumerate(pieces):
        record = names[offset:offset+width]
        offset += width
        group = f"Record{j}"
        data = ", ".join("z."+v for v in record)
        stores.extend([f"    struct alignas({4*width}) {group} {{ S v[{width}]; }};",
                       f"    __shared__ {group} slot{j}[threads];",
                       f"    slot{j}[lane] = {group}{{{{{data}}}}};"])
        loads.append(f"    const {group} input{j} = slot{j}[previous];")
        loads.extend(f"    prev.{v} = input{j}.v[{k}];" for k, v in enumerate(record))
    assert offset == len(names)
    code = _replace(code, "    __shared__ S words[fields][threads];\n", "")
    start = code.index("    #pragma unroll", code.index("    const Quotient z = quotient"))
    end = code.index("    emit<Multiplier>", start)
    mask = ["    __syncthreads();", "    if (lane<2 || pos>=size) return;", "    Quotient prev;"]
    return code[:start]+"\n".join(stores+mask+loads)+"\n"+code[end:]


def record_check(original, aligned, *, source_count=7):
    """Execute the generated lane stores and loads with tagged words on the host."""
    functions = []
    for name, code, shared in (("prior", original, False), ("aligned", aligned, True)):
        packed = vector_transfer(code, shared, source_count=source_count)
        start = packed.index("    struct alignas(16) Record0")
        end = packed.index("    emit<Multiplier>", start)
        transfer = packed[start:end].replace("__shared__", "static")
        transfer = _replace(transfer, "    __syncthreads();", "    if (writing) return;")
        tag_sources = ""
        extra = ""
        if shared and source_count:
            tag_sources = f"for (int j=0; j<{source_count}; ++j) z.source[j] = 32*lane+11+j;"
            extra = f"for (int j=0; j<{source_count}; ++j) assert(prev.source[j] == 32*previous+11+j);"
        functions.append("""
void check_"""+name+"""() {
    for (U block : {0u,1u,8256u}) {
        for (bool writing : {true,false}) {
            for (int lane=0; lane<threads; ++lane) {
                const int previous = lane ? lane-1 : 0;
                const U pos = block*payload+lane-2;
                Quotient z{};
                for (int j=0; j<11; ++j) z.z[j] = 32*lane+j;
                """+tag_sources+"""
                [&]() {
"""+transfer+"""
                    for (int j=0; j<11; ++j) assert(prev.z[j] == 32*previous+j);
                    """+extra+"""
                }();
            }
        }
    }
}
""")
    return "\n".join(functions)+"\nvoid check_records() { check_prior(); check_aligned(); }\n"


def banks():
    # At width w a 128-byte operation uses at most 32/w lanes. Both
    # non-wrapping reads and writes visit disjoint banks in every group.
    for width in (1, 2, 4):
        for count in (256, (1 << 21) % 254+2):
            for delta in (0, -1):
                for start in range(0, 256, 32//width):
                    lanes = range(start, start+32//width)
                    active = [i for i in lanes if delta == 0 or 2 <= i < count]
                    tags = [width*(i+delta)+k for i in active for k in range(width)]
                    assert len({v % 32 for v in tags}) == len(tags)
                    assert all(0 <= v < 256*width for v in tags)


def compare(folder, code, aligned):
    results = {}
    for packed in (False, True):
        (folder/KERNEL).write_text(vector_transfer(code, aligned) if packed else code)
        for name, ops in kernels(folder, CARRY):
            assert ops["bar.sync"] == 2 and ops["mul.hi.s64"] == int(aligned)
            mult = next(v for v in (1, 3) if f"Li{v}E" in name)
            vectors = {k: v for k, v in ops.items() if "shared.v" in k}
            if packed:
                assert sum(vectors.values()) == (10 if aligned else 6)
            count = sum(ops.values())
            results[mult, packed] = count
            print("Aligned, vector, multiplier, count, vectors", aligned, packed, mult, count, vectors)
    assert len(results) == 4
    return results


def compile_check(folder, *, grid=axes):
    banks()
    (folder/"cuda_runtime.h").write_text(RUNTIME)
    left, right = grid()
    for i, d in zip((0, -1), AXES, strict=True):
        (folder/PLAN).write_text("".join(ordinary_plan(d, v) for v in (1, 3)))
        original = signed_source((ROOT/KERNEL).read_text(), False)
        control = compare(folder, original, False)
        compact = compare(folder, compact_slope(original), False)
        _, a, x = left[i]
        _, b, y = right[i]
        group = tuple(sorted(a+b))
        order = list(group)+[j for j in range(11) if j not in group]
        plans = [SharedRound(group, x*y, v) for v in (1, 3)]
        (folder/PLAN).write_text("".join(specialization(p, order, True) for p in plans))
        (folder/KERNEL).write_text(kernel(plans[0]))
        compile_oracle(folder, plans[0], order, record_check(original, kernel(plans[0])))
        trial = compare(folder, kernel(plans[0]), True)
        for mult in (1, 3):
            assert control[mult, False] == 770
            old = min(results[mult, packed] for results in (control, compact) for packed in (False, True))
            total = 9_094_660_608+(old-770)*8257*256
            for packed in (False, True):
                count = trial[mult, packed]
                saving = (old-count)*8257*256/total
                print("Endpoint, multiplier, count, matched reduction %, meets threshold",
                      i, mult, count, round(100*saving, 6), saving >= .02658)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the integer and signed carry checks")
    parser = ArgumentParser()
    parser.add_argument("--anchor", action="store_true", help="check even d and the 2,400-axis grid")
    options = parser.parse_args()
    grid = axes
    if options.anchor:
        from gfn_anchor_grid import axes as grid
    bounds()
    bad_lift()
    exact_tie(anchor=options.anchor)
    controls(even=options.anchor)
    connected(grid=grid)
    with TemporaryDirectory() as tmp:
        compile_check(Path(tmp), grid=grid)
