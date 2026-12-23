"""Host replay of GFN witness multipliers with separate lazy and wide biases."""

from fractions import Fraction
from hashlib import sha256
from math import prod
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from unittest.mock import patch

from gfn_bases import LOW, HIGH, carry
import gfn_bridge as bridge


INPUTS = (LOW-2, 84_000_015, HIGH+2)
WIDE = (1, 3, 5, 7)
LAZY = (*WIDE, 9, 11, 13, 15)
replace = carry.replace_once
L = carry.N


def limits(small):
    fields = carry.LAZY if small else carry.REF
    exponent = 24 if small else 25
    scalar = max(LAZY if small else WIDE)
    smallest, largest = INPUTS[0] << 53, INPUTS[-1] << 53
    offset = (1 << exponent) + int(small)
    bound = largest // (2 if small else 1) + offset
    modulus = prod(fields)
    load = Fraction(L*bound**2*(1 if small else scalar), modulus)
    error = Fraction(9 if small else 10, modulus >> 165)
    assert load+error < (1 if small else Fraction(1, 2))
    assert 2*bound < prod(fields[:3]) and bound < 1 << 80
    # For the signed top word, the nonnegative offset lies in [0, 2^17).
    # The two full low words can independently be maximal in this bound.
    radix = 1 << 32
    for q in fields:
        r1, r2, r3 = (pow(radix, i, q) for i in (1, 2, 3))
        correction = q-((r3 << 16) % q)
        z = (radix-1)*(r1+r2)+((1 << 17)-1)*r3+correction
        assert z < 1 << 64 and (z >> 32)+q < radix and (z >> 32) < 2*q
    # Normalize by B^2, bounding each factor over the entire interval.
    relative = Fraction(1, 2 if small else 1) + Fraction(offset, smallest)
    scaled = scalar*L*relative**2
    radius = scaled + Fraction(1, 2) + Fraction(1, 2*smallest)
    assert radius < 1 << exponent
    assert (radius+(1 << exponent))*INPUTS[-1] < 1 << 53
    assert Fraction(1 << 26, INPUTS[0])+Fraction(2*INPUTS[-1], 1 << 32) < 1
    assert (1 << 58)//INPUTS[0] < 1 << 32 and (1 << 26) < INPUTS[0]

    # Each weight is canonical. The lift index is between 0 and 6.
    # Propagate signed intervals separately to avoid an unsafe sum of maxima.
    words = [carry.columns(modulus//q) for q in fields]
    qwords = carry.columns(modulus)
    maximum_bias = (largest**2+largest)//2 + (largest**2 << exponent)
    additions = [0, 1 << 25, INPUTS[-1]//2, 1 << 25, (1 << 27)-1, maximum_bias >> 133]
    lo, hi = 0, 0
    peak = 0
    for k, shift in enumerate((27, 26, 27, 26, 27, 26)):
        total = sum((p-1)*row[k] for p, row in zip(fields, words, strict=True))
        a = scalar if small else 1
        low = -a*6*qwords[k]+lo
        high = a*total+additions[k]+hi
        peak = max(peak, -low, high)
        assert peak < 1 << 63
        lo, hi = low >> shift, high >> shift
    print("Lazy" if small else "Wide", "CRT ratio, error ceiling, peak, third bound",
          float(load), float(error), peak, int(radius))


def controls():
    assert INPUTS[1] % 210 == 15
    for d in INPUTS:
        b = d << 53
        old = (b*b+b)//2 + (b*b << 24)
        wide = (b*b+b)//2 + (b*b << 25)
        constant = -(L-2)*b*b
        bad_wide = (old+5*constant) >> 159
        bad_lazy = (old+17*(constant//4)) >> 159
        assert bad_wide < 0 and bad_lazy < 0
        partial = (d*d >> 1) + (1 << 25)
        words = [0, 1 << 25, d//2, 1 << 25, partial % (1 << 27), (d*d >> 2)+(partial >> 27)]
        assert words == carry.columns(wide)
        wrong_high = (d*d >> 3)+(partial >> 27)
        bad_zero = wide+((wrong_high-words[-1]) << 133)
        assert (bad_zero//(b*b))-(1 << 25) != 0
        print("D, bad x5 prefixes wide/lazy, wrong zero third",
              d, bad_wide, bad_lazy, (bad_zero//(b*b))-(1 << 25))


def headers():
    """Extend the shared constants only for wide. Keep the lazy bias intact."""
    originals = {}
    for name in ("quartet_radix.h", "quartet_carry.cuh", "quartet_lazy_carry.cuh"):
        source = (carry.HERE/name).read_text()
        assert source == (carry.PROJECT/name).read_text()
        originals[name] = source
    radix = replace(originals["quartet_radix.h"], "\n}", """
constexpr int64_t wide_partial = (square >> 1) + (int64_t(1) << 25);
constexpr int64_t wide_bias106 = wide_partial & ((1 << 27)-1);
constexpr int64_t wide_bias133 = (square >> 2) + (wide_partial >> 27);
}""")
    wide = originals["quartet_carry.cuh"].split("inline void carry_square")[0]
    for suffix in ("106", "133"):
        wide = replace(wide, "quartet_radix::bias"+suffix, "quartet_radix::wide_bias"+suffix)
    wide = replace(wide, "S(last)-(1<<24)", "S(last)-(1<<25)")
    wide = wide[:wide.index("// An extra 2^24")] + wide[wide.index("template<U a>\n__device__ __forceinline__ Split"):]
    lazy = originals["quartet_lazy_carry.cuh"].split("inline void carry_lazy")[0]
    assert "quartet_lazy::carry<3>" in originals["quartet_lazy_carry.cuh"]
    assert "quartet_carry::carry<3>" in originals["quartet_carry.cuh"]
    bench = (carry.PROJECT/"quartet_bench.cu").read_text()
    assert "quartet_carry::carry<3072>" in bench and "quartet_carry::carry<1024>" in bench
    return radix, wide, lazy


def dispatcher(kind):
    """Generate the witness-specific launch calls and reject an unknown scalar."""
    small = kind == "lazy"
    scale = 1024 if kind == "fold" else 1
    namespace = "quartet_lazy" if small else "quartet_carry"
    args = "const uint32_t* src, uint32_t* dst"
    params = "src, dst"
    if small:
        args += ", const uint8_t* parity, uint8_t* next"
        params += ", parity, next"
    rows = [f"inline bool dispatch_{kind}({args}, unsigned scalar) {{",
            f"    constexpr unsigned threads = {namespace}::threads;",
            f"    constexpr unsigned blocks = ({namespace}::N+threads-3)/(threads-2);",
            "    switch (scalar) {"]
    for a in LAZY if small else WIDE:
        rows.append(f"    case {a}: {namespace}::carry<{scale*a}><<<blocks,threads>>>({params}); return true;")
    rows.extend(["    default: return false;", "    }", "}"])
    return "\n".join(rows)


def reference(kind):
    """Adapt only the driver sizes, radix, multipliers and call to the dispatcher."""
    path = {"ref": "carry-lab/host.cpp", "fold": "carry-lab/fold.cpp",
            "lazy": "lazy-carry/host.cpp"}[kind]
    code = carry.clean((carry.HERE.parent/path).read_text())
    code = replace(code, 'const Z B("713374297265545983033344");', 'const Z B = Z(D)<<53;')
    code = replace(code, "constexpr U num=32768;", f"constexpr U num={carry.COUNT};")
    code = replace(code, "int main()", "void execute()")
    if kind != "lazy":
        assert code.count("1UL<<24") == 2
        code = code.replace("1UL<<24", "1UL<<25")
    args = "src.get(),dst.get()" + (",parity.get(),next.get()" if kind == "lazy" else "")
    scale = "1024*" if kind == "fold" else ""
    code = replace(code, f"carry<{scale}a>({args});", f"assert(dispatch_{kind}({args},a));")
    scalars = LAZY if kind == "lazy" else WIDE
    invalid = (0, 2, max(scalars)+2)
    nulls = "nullptr,nullptr" + (",nullptr,nullptr" if kind == "lazy" else "")
    checks = [f"assert(!dispatch_{kind}({nulls},{a}));" for a in invalid]
    checks += [f"test<{a}>();" for a in scalars]
    return replace(code, "test<1>();\n    test<3>();", "\n    ".join(checks))


def replay(folder, radix, wide, lazy):
    with patch.object(carry, "INPUTS", ()):
        setup = carry.host_code().split("int main(){")[0]
    units = [setup]
    calls = []
    for d in INPUTS:
        units.extend([f"#define QUARTET_ODD {d}", f"namespace radix_{d} {{",
                      *(carry.clean(x) for x in (radix, wide, lazy))])
        for kind in ("ref", "fold", "lazy"):
            launch = dispatcher(kind).replace("<<<blocks,threads>>>", "")
            units.extend([launch, f"namespace {kind} {{", reference(kind), "}"])
            calls.append(f"radix_{d}::{kind}::execute();")
        units.extend(["}", "#undef QUARTET_ODD"])
    source = "\n".join([*units, "int main(){", *calls, "}"])
    binary = folder/"controls"
    subprocess.run(["clang++", "-std=c++17", "-O1", "-isystem", "/opt/homebrew/include",
                    "-L/opt/homebrew/lib", "-x", "c++", "-", "-lgmpxx", "-lgmp", "-o", binary],
                   input=source, text=True, check=True, timeout=40)
    lines = subprocess.check_output([binary], text=True, timeout=20).splitlines()
    expected = (WIDE+WIDE+LAZY)*len(INPUTS)
    crossings = moves = 0
    for a, line in zip(expected, lines, strict=True):
        stats = {k:int(v) for k, v in re.findall(r"(\w+)=(\d+)", line)}
        assert line.startswith("PASS") and stats["multiplier"] == a
        assert stats["digits"] == carry.COUNT and stats["splits"] == carry.COUNT+2
        assert stats["residues"] == 6*carry.COUNT
        if "crossings" in stats:
            assert stats["crossings"] > 0 and stats["corrections"] > 0
            crossings += stats["crossings"]
            moves += stats["corrections"]
    print("Host SHA256", sha256(source.encode()).hexdigest())
    print("Runs, splits, residues, crossings, corrections",
          len(lines), len(lines)*(carry.COUNT+2), len(lines)*6*carry.COUNT, crossings, moves)


def comparisons(folder, radix, wide):
    (folder/"quartet_radix.h").write_text(radix)
    (folder/"quartet_carry.cuh").write_text(wide)
    code = (bridge.HERE/"gfn_bridge.cuh").read_text()
    code = replace(code, "(1u << 24) + Small", "Small ? (1u << 24)+1 : (1u << 25)")
    (folder/"gfn_bridge.cuh").write_text(code)
    for d in (INPUTS[0], INPUTS[-1]):
        b = d << 53
        limit = b+(1 << 25)
        with patch.multiple(bridge, HERE=folder, ENGINE=folder, D=d, B=b,
                            MODULUS=b**bridge.LENGTH+1, REGULAR_BOUND=limit,
                            LAZY_BOUND=b//2+(1 << 24)+1):
            # Use distinct paths so the dynamic loader never reuses the first D.
            build = folder/str(d)
            build.mkdir()
            run = bridge.build(build)
            bridge.validate(run)
            for sign in (-1, 1):
                edge = bridge.pack([sign*limit]*bridge.LENGTH)
                assert run(None, edge, edge, None) == 0
                assert run(None, edge, None, None) == 4


if __name__ == "__main__":
    limits(False)
    limits(True)
    controls()
    with TemporaryDirectory() as tmp:
        files = headers()
        replay(Path(tmp), *files)
        comparisons(Path(tmp), *files[:2])
    generic = 816_624*.011020750
    print("Extra generic seconds, checking share", generic, (35027.35+generic)/2085772.633)
