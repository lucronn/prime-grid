"""Host-only shift-44 GFN carry specializations and independent exact controls."""

from fractions import Fraction
from hashlib import sha256
from math import prod
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from unittest.mock import patch

from gfn_bases import carry
import gfn_bridge as bridge
from gfn_rectangle import L, SHIFT, SIDE, axes

replace = carry.replace_once
MINIMUM = 39_495_053_633
MAXIMUM = 46_590_907_271
EXTRA = 1 << 24


def bounds(lazy):
    fields = carry.LAZY if lazy else carry.REF
    smallest = MINIMUM << SHIFT
    largest = MAXIMUM << SHIFT
    divisor = 2 if lazy else 1
    offset = EXTRA + int(lazy)
    bound = largest//divisor + offset
    modulus = prod(fields)
    load = Fraction(L*bound**2*(1 if lazy else 3), modulus)
    error = Fraction(9 if lazy else 10, modulus >> 165)
    assert load+error < (1 if lazy else Fraction(1, 2))
    assert 2*bound < prod(fields[:3]) and bound < 1 << 80
    relative = Fraction(1, divisor) + Fraction(offset, smallest)
    radius = 3*L*relative**2 + Fraction(1, 2) + Fraction(1, 2*smallest)
    assert radius < EXTRA and MAXIMUM*(radius+EXTRA) < 1 << (150-2*SHIFT)
    assert radius+EXTRA < 1 << (71-SHIFT)
    # Bound all signed column sums, including carry propagation and bias.
    words = [carry.columns(modulus//q) for q in fields]
    qwords = carry.columns(modulus)
    upper_bias = ((largest**2+largest)//2 + EXTRA*largest**2) >> 133
    additions = [0, (1 << 26)-1, MAXIMUM >> 10, (1 << 26)-1, (1 << 27)-1, upper_bias]
    scalar = 3 if lazy else 1
    lo = hi = peak = 0
    for k, width in enumerate((27, 26, 27, 26, 27, 26)):
        total = sum((p-1)*row[k] for p, row in zip(fields, words, strict=True))
        low = -scalar*6*qwords[k]+lo
        high = scalar*total+additions[k]+hi
        peak = max(peak, -low, high)
        assert peak < 1 << 63
        lo, hi = low >> width, high >> width
    for q in fields:
        r1, r2, r3 = (pow(2, 32*i, q) for i in (1, 2, 3))
        correction = q-((r3 << 16) % q)
        z = ((1 << 32)-1)*(r1+r2)+((1 << 17)-1)*r3+correction
        assert z < 1 << 64 and (z >> 32)+q < 1 << 32 and (z >> 32) < 2*q
    print("Lazy" if lazy else "Wide", "load, error, peak, third bound, signed limb bound",
          float(load), float(error), peak, int(radius), (bound+(1 << 64)-1) >> 64)


def controls(inputs):
    assert (1 << 35) < MINIMUM <= MAXIMUM < 1 << 36
    loss = Fraction(1 << 32, MINIMUM)+Fraction(MAXIMUM << 27, 1 << 64)
    assert loss < 1 and MAXIMUM << 27 < 1 << 63
    assert (1 << 64)//MINIMUM < 1 << 32
    print("Reciprocal loss ceiling", float(loss))
    for d in inputs:
        b = d << SHIFT
        coefficient = (b*b+b)//2 + EXTRA*b*b
        t = d*d*(2*EXTRA+1)
        words = [0, (d & 1023) << 16, d >> 10, (t & ((1 << 19)-1)) << 7,
                 (t >> 19) & ((1 << 27)-1), t >> 46]
        assert words == carry.columns(coefficient) and t < 1 << 97
        # A one-unit error in the column at bit 80 corrupts zero.
        assert (coefficient+(1 << 80)) % b != b//2
        reciprocal = ((1 << 64)-1)//d
        assert reciprocal == (1 << 64)//d
        for width in (26, 27):
            base = 1 << width
            changes = [0, 0]
            for q in (0, 1, 2, base//2-1, base//2, base-2, base-1, base):
                for delta in (-1, 0, 1):
                    m = q*d+delta
                    if not 0 <= m < d*base:
                        continue
                    r, x = divmod(m, base)
                    estimate = ((r >> (32-width))*reciprocal) >> 32
                    rem = (r << width)+x-estimate*d
                    assert 0 <= rem < 2*d
                    fix = int(rem >= d)
                    assert (estimate+fix, rem-fix*d) == divmod(m, d)
                    changes[fix] += 1
            assert min(changes) > 0
            print("D, width, without/with correction", d, width, changes)


DIVISION = """
template<U bits>
__device__ __forceinline__ U divide(W& r, U x) {
    constexpr U reciprocal = U(~W(0)/D);
    const U top = U(r >> (32-bits));
    const U q = __umulhi(top, reciprocal);
    const W rem = (r << bits) + x - W(q)*D;
    r = rem < W(D) ? rem : rem-D;
    return q + U(rem >= W(D));
}
"""

SPLIT = """
    // Each column already passed its carry up. Retain only its own bits.
    constexpr U mask17 = (1u << 17)-1;
    constexpr U mask18 = (1u << 18)-1;
    W r = W(x5 >> 17);
    const U q3 = divide<26>(r, ((U(x5) & mask17) << 9) | ((U(x4) & mask27) >> 18));
    const U q2 = divide<27>(r, ((U(x4) & mask18) << 9) | ((U(x3) & mask26) >> 17));
    const U q1 = divide<26>(r, ((U(x3) & mask17) << 9) | ((U(x2) & mask27) >> 18));
    const U q0 = divide<27>(r, ((U(x2) & mask18) << 9) | ((U(x1) & mask26) >> 17));
    W s = (W(q3) << 9) | (q2 >> 18);
    const U last = divide<27>(s, ((q2 & mask18) << 9) | (q1 >> 17));
    const I first = ((x1 & mask17) << 27) + (x0 & mask27);
    const I second = (I(q1 & mask17) << 27) + q0;
    return {{first - (I(1)<<43), I(r)-D/2},
            {second - (I(1)<<43), I(s)-D/2},
            S(last)-(1<<24)};
"""


def radix_header(d):
    b = d << SHIFT
    words = carry.columns((b*b+b)//2 + EXTRA*b*b)
    assert words[0] == 0
    constants = [f"constexpr int64_t bias{start} = {word}LL;"
                 for start, word in zip(carry.SHIFTS[1:], words[1:], strict=True)]
    return "\n".join(["#pragma once", "#include <stdint.h>", "namespace quartet_radix {",
                      f"constexpr int64_t D = {d}LL;", *constants, "}"])


def header(lazy):
    name = "quartet_lazy_carry.cuh" if lazy else "quartet_carry.cuh"
    source = (carry.HERE/name).read_text()
    assert source == (carry.PROJECT/name).read_text()
    source = source.split("inline void carry_")[0].replace("2^53", "2^44")
    start = source.index("// Divide r*")
    source = source[:start] + DIVISION + source[source.index("struct Digit"):]
    source = replace(source, "    S high;", "    I high;")
    for old, start, prev in (("33554432", 27, "x0"), ("D/2", 53, "x1"), ("33554432", 80, "x2")):
        source = replace(source, f"+ {old} + ({prev}", f"+ quartet_radix::bias{start} + ({prev}")
    start = source.index("\n", source.index("const I x5 ="))
    end = source.index("\n}", start)
    source = source[:start] + SPLIT + source[end:]
    source = replace(source, "S high = parts.first.high", "I high = parts.first.high")
    source = replace(source, "S(low >> 53)", "(low >> 44)")
    source = replace(source, "0x1fffffu) | (U(high) << 21)", "0xfffu) | (U(high) << 12)")
    source = replace(source, "const S hi = high >> 11;", "const S hi = S(high >> 20);")
    if lazy:
        source = replace(source, "const S rounded = high + S((low+(I(1)<<52)) >> 53);",
                         "const I rounded = high + ((low+(I(1)<<43)) >> 44);")
        source = replace(source, "S(rounded > S(D/2)) - S(rounded < -S(D/2))",
                         "S(rounded > D/2) - S(rounded < -D/2)")
        source = replace(source, "high -= c*S(D);", "high -= c*D;")
    return source


def reference(path, shift, radix_expression=None):
    if radix_expression is None:
        radix_expression = f"Z(static_cast<long>(D))<<{shift}"
    code = carry.clean((carry.HERE.parent/path).read_text())
    code = replace(code, 'const Z B("713374297265545983033344");',
                   f"const Z B = {radix_expression};")
    code = replace(code, "Z(d.high)<<53", f"Z(static_cast<long>(d.high))<<{shift}")
    code = replace(code, "constexpr U num=32768;", f"constexpr U num={carry.COUNT};")
    return replace(code, "int main()", "void execute()")


def replay(folder, inputs, wide, lazy, shift=SHIFT, make_radix=radix_header, *,
           radix_expression=None, make_reference=reference):
    with patch.object(carry, "INPUTS", ()):
        setup = carry.host_code().split("int main(){")[0]
    units = [setup]
    calls = []
    for d in inputs:
        units.extend([f"namespace radix_{d} {{", carry.clean(make_radix(d)),
                      carry.clean(wide), carry.clean(lazy)])
        for kind, path in (("wide", "carry-lab/host.cpp"), ("fold", "carry-lab/fold.cpp"),
                           ("lazy", "lazy-carry/host.cpp")):
            units.extend([f"namespace {kind} {{", make_reference(path, shift, radix_expression), "}"])
            calls.append(f"radix_{d}::{kind}::execute();")
        units.append("}")
    source = "\n".join([*units, "int main(){", *calls, "}"])
    binary = folder/"controls"
    subprocess.run(["clang++", "-std=c++17", "-O1", "-fsanitize=undefined", "-fno-sanitize-recover=all",
                    "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib", "-x", "c++", "-",
                    "-lgmpxx", "-lgmp", "-o", binary], input=source, text=True, check=True, timeout=40)
    lines = subprocess.check_output([binary], text=True, timeout=20).splitlines()
    assert len(lines) == 6*len(inputs)
    crossings = corrections = 0
    for i, line in enumerate(lines):
        stats = {k:int(v) for k, v in re.findall(r"(\w+)=(\d+)", line)}
        assert line.startswith("PASS") and stats["multiplier"] == (1, 3)[i % 2]
        assert stats["digits"] == carry.COUNT and stats["splits"] == carry.COUNT+2
        assert stats["residues"] == 6*carry.COUNT
        if i % 6 >= 4:
            assert stats["crossings"] > 0 and stats["corrections"] > 0
            crossings += stats["crossings"]
            corrections += stats["corrections"]
    print("Host SHA256", sha256(source.encode()).hexdigest())
    print("Runs, splits, residues, crossings, corrections",
          len(lines), len(lines)*(carry.COUNT+2), len(lines)*6*carry.COUNT, crossings, corrections)


def comparisons(folder, inputs, wide, shift=SHIFT, make_radix=radix_header):
    (folder/"quartet_carry.cuh").write_text(wide)
    code = (bridge.HERE/"gfn_bridge.cuh").read_text()
    code = replace(code, "I(quartet_radix::D) << 21", f"I(quartet_radix::D) << {shift-32}")
    (folder/"gfn_bridge.cuh").write_text(code)
    for d in inputs:
        (folder/"quartet_radix.h").write_text(make_radix(d))
        compare_radix(folder, d, d << shift, shift)


def compare_radix(folder, d, b, shift):
    limit = b+EXTRA
    with patch.multiple(bridge, HERE=folder, ENGINE=folder, D=d, B=b,
                        MODULUS=b**bridge.LENGTH+1, REGULAR_BOUND=limit,
                        LAZY_BOUND=b//2+EXTRA+1):
        build = folder/str(d)
        build.mkdir()
        run = bridge.build(build)
        bridge.validate(run)
        for sign in (-1, 1):
            edge = bridge.pack([sign*limit]*bridge.LENGTH)
            assert run(None, edge, edge, None) == 0
            assert run(None, edge, None, None) == 4
        around = [sign*((1 << shift)+delta) for sign in (-1, 1) for delta in (-1, 0, 1)]
        digits = [around[i % len(around)] for i in range(bridge.LENGTH)]
        flags = bridge.Flags(*(digit & 1 for digit in digits))
        out = bridge.Words()
        assert run(out, bridge.pack(digits, bridge.LAZY), None, flags) == 0
        assert bytes(out) == bytes(bridge.pack(digits))


def main():
    left, right = axes()
    inputs = [left[i]*right[i] for i in (0, SIDE//2, SIDE-1)]
    assert inputs[0] == MINIMUM and inputs[-1] == MAXIMUM
    bounds(False)
    bounds(True)
    controls(inputs)
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        wide = header(False)
        replay(folder, inputs, wide, header(True))
        comparisons(folder, inputs, wide)


if __name__ == "__main__":
    main()
