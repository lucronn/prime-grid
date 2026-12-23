"""Replay the signed carry with GMP and count compiler instructions without a GPU."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_dither_columns_ptx import CARRY, ROOT, RUNTIME, kernels
from gfn_dither_device import header, initializer, row
from gfn_five_sources import _replace
from gfn_packed_schedule import AXES
from gfn_pair_envelope import FIELDS, R, SignedCarry, center, word_bounds

KERNEL = "gfn_dither_carry.cuh"
PLAN = "gfn_dither_plan.h"


def specialization(d, multiplier, *, shift=8):
    carry = SignedCarry((d << shift)**4, multiplier)
    folded = [f"{w*(2-q)%R}u" for w, q in zip(carry.weights, FIELDS, strict=True)]
    cancel = [center(-carry.radix, q) for q in FIELDS]
    parity = [x & 1 for x in carry.whole]
    values = [initializer(v) for v in (FIELDS, carry.weights, folded, carry.raw,
                                      cancel, ["false"]*len(FIELDS), parity)]
    high, low = map(list, zip(*carry.slope, strict=True))
    frac_high, frac_low = zip(*carry.fraction, strict=True)
    last = high[-1]
    high[-1] = 0
    values.extend([str(carry.reciprocal), f"{last}LL", row(high, 10), row(low),
                   row(frac_high), row(frac_low), initializer(row(r) for r in carry.rows)])
    return f"""template<>
DITHER_STEP constexpr Plan parameters<{multiplier}>() {{
    return {initializer(values)};
}}
"""


def signed_source(source, parity):
    # The ABI stores a signed word's bit pattern in a 32-bit unsigned slot.
    source = _replace(source, """    if (t>q/2) t -= q;
    if (t<-q/2) t += q;
""", "")
    source = _replace(source, "U(word<0 ? word+p.q[j] : word)", "U(word)")
    if parity:
        return source
    # Retain the pointer arguments so the same host replay can poison them.
    source = _replace(source, """    x.diagonal = (i&1) ? 0 : parity[i/2]^parity[i/2+n/2];
    U odd = x.diagonal;""", "    (void)parity;")
    source = _replace(source, "        odd ^= U(x.t[j]);\n", "")
    source = _replace(source, "    odd &= 1;\n", "")
    source = _replace(source, """    const S estimate = high(S(top>>24),p.reciprocal);
    x.t[11] = -(((estimate+1-S(odd)) & ~1)+S(odd));""",
                      "    x.t[11] = -high(S((top+p.high_slope/2)>>24),p.reciprocal);")
    source = _replace(source, """    U bit = U(small);
    #pragma unroll
    for (int j=0; j<12; ++j) bit ^= U(x.t[j])&p.parity[j];
    Quotient result;
    result.parity = bit&1;""", "    Quotient result;")
    source = _replace(source, "next[i] = uint8_t(x.diagonal^prev.parity);", "(void)next;")
    for line in ("    U diagonal;", "    U parity;", "    __shared__ U bits[threads];",
                 "    bits[lane] = z.parity;", "    prev.parity = bits[previous];"):
        source = _replace(source, line+"\n", "")
    return source


def host_check(parity):
    # Reuse the independent GMP oracle for random and extreme coefficients.
    source = (ROOT/"gfn_dither_device_test.cpp").read_text()
    source = source[:source.index("// Use the correct physical inverse scale")]+source[
        source.index("// Synthesize coefficients"):source.index("#ifdef DITHER_COMBINED\nusing Wide")]
    source = _replace(source, '#include "gfn_dither_boundary.h"', "#include <gmpxx.h>")
    source = _replace(source, "using dither_boundary::encode;\nusing dither_boundary::decode;", "")
    source = _replace(source, "const auto& primes = dither_boundary::fields;",
                      "constexpr U primes[] = "+initializer(FIELDS)+";")
    source = _replace(source, "19*product/20", "495*product/1000")
    source = _replace(source, "c = product/2;", "c = limit-1;")
    # Odd positions require even coefficients. Keep both exact guard edges
    # at even positions so the parity fixture never nudges either one.
    source = _replace(source, "i%32 == 1) c = -limit;", "i%32 == 4) c = -limit;")
    source = _replace(source, """        for (int j=0; j<fields; ++j)
            src.words[j*n+i] = mod(c*factor(primes[j],5),primes[j]);""",
                      """        for (int j=0; j<fields; ++j) {
            const U q = primes[j];
            const U x = mod(c*factor(q,5),q);
            src.words[j*n+i] = (random_word()&1) ? x-q : x;
        }""")
    source = _replace(source, """            const U word = actual.words[j*n+i];
            assert(word<primes[j] && mod((Z(word)<<64)-digit,primes[j]) == 0);""",
                      """            const S word = S(actual.words[j*n+i]);
            assert(-S(primes[j]) < word && word < S(primes[j]));
            assert(mod((Z(word)<<64)-digit,primes[j]) == 0);""")
    if parity:
        source = _replace(source, """    src.parity[0] ^= 1;
    assert(!(both<A>(src,draws) == actual));""",
                          """    src.parity[0] ^= 1;
    assert(both<A>(src,draws).words != actual.words);""")
    else:
        source = _replace(source, "        assert(mod(z,2) == chosen.parity);\n", "")
        source = _replace(source, "        assert(actual.parity[i] == mod(digit,2));\n", "")
        source = _replace(source, """    src.parity[0] ^= 1;
    assert(!(both<A>(src,draws) == actual));""",
                          """    src.parity[0] ^= 1;
    assert(both<A>(src,draws) == actual);""")
    return source+"}\nint main() { extreme<1>(); extreme<3>(); }\n"


def compile_check(folder, d, parity):
    src = folder/"check.cpp"
    src.write_text(host_check(parity))
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", f"-DPACKED_D={d}u",
         "-I", folder, "-I", ROOT, "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         src, "-lgmpxx", "-lgmp", "-o", folder/"check"], timeout=25, check=True)
    run([folder/"check"], timeout=15, check=True)


def count(folder, d):
    result = {}
    for name, ops in kernels(folder, CARRY, f"-DPACKED_D={d}u"):
        assert ops["bar.sync"] == 2
        multiplier = next(a for a in (1, 3) if f"Li{a}E" in name)
        result[multiplier] = sum(ops.values())
    assert sorted(result) == [1, 3]
    return result


def comparison(folder):
    word_bounds()
    (folder/"cuda_runtime.h").write_text(RUNTIME)
    original = (ROOT/KERNEL).read_text()
    for d in AXES:
        (folder/PLAN).write_text(header(d))
        (folder/KERNEL).write_text(original)
        reference = count(folder, d)
        (folder/PLAN).write_text(specialization(d, 1)+specialization(d, 3))
        tests = {}
        for parity in (True, False):
            (folder/KERNEL).write_text(signed_source(original, parity))
            compile_check(folder, d, parity)
            tests[parity] = count(folder, d)
        for a in (1, 3):
            print("D, multiplier, original, signed with and without parity",
                  d, a, reference[a], tests[True][a], tests[False][a])
            assert tests[False][a] < tests[True][a]
            assert tests[False][a] < reference[a]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the signed carry controls")
    with TemporaryDirectory() as tmp:
        comparison(Path(tmp))
