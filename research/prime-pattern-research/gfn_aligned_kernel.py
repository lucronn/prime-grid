"""Generate the shared-factor carry and test its host and virtual device paths."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_aligned_carry import Aligned, FIELDS, N, R, SignedCarry, axes, center
from gfn_dither_columns_ptx import CARRY, ROOT, RUNTIME, kernels
from gfn_dither_device import initializer, row
from gfn_five_sources import _replace
from gfn_pair_kernel import KERNEL, PLAN, host_check, signed_source


SHUFFLE = """
__device__ __forceinline__ int __shfl_up_sync(unsigned mask,int x,unsigned distance) {
    return __nvvm_shfl_sync_up_i32(mask,x,distance,0);
}
"""

# A block has two leading halos. All lanes participate in both barriers
# and each warp shuffle, including the lanes past the last valid digit.
WRITE = """
    __shared__ S extra[7][threads];
    #pragma unroll
    for (int j=0; j<7; ++j) extra[j][lane] = x.t[j+4];
"""
READ = """
    #pragma unroll
    for (int j=0; j<7; ++j) prev.source[j] = extra[j][previous];
"""
WRITE_WARP = """
    __shared__ S extra[7][threads/32];
    if (lane%32==31) {
        #pragma unroll
        for (int j=0; j<7; ++j) extra[j][lane/32] = x.t[j+4];
    }
"""
READ_WARP = """
    #pragma unroll
    for (int j=0; j<7; ++j) {
        const S local = __shfl_up_sync(0xffffffffu,x.t[j+4],1);
        prev.source[j] = (lane%32 || !lane) ? local : extra[j][previous/32];
    }
"""

CORRECTION = """
    I sum = 0;
    #pragma unroll
    for (int k=0; k<12; ++k) sum += x.t[k];
    const W product = W(U(small))*p.d;
    const I scaled = I(product)-(small<0 ? I(p.d)<<32 : 0);
    const I h = scaled+dot<Paired>(x.t,p.remainder,x.common);
    const I correction = h*4096-Multiplier*sum;
    Quotient result;
    #pragma unroll
    for (int j=0; j<fields; ++j) {
        const I value = j<4 ? dot<Paired>(x.t,p.matrix[j],x.common)+small
                            : dot<Paired,4>(x.t,p.matrix[j],x.subtotal)+correction;
        result.z[j] = montgomery(value,p.q[j],false);
    }
    #pragma unroll
    for (int j=0; j<7; ++j) result.source[j] = x.t[j+4];
"""

EMIT = """
        I value;
        if (j<4) {
            value = I(x.t[j])*p.raw[j]+(i ? prev.z[j] : -prev.z[j]);
        } else {
            const I previous = I(prev.source[j-4])*p.raw[j]+prev.z[j];
            value = I(current.z[j])*p.cancel[j]+(i ? previous : -previous);
        }
"""


def specialization(plan, order, aligned, *, source_count=7):
    """Dot columns are permuted but global addresses use the original j."""
    def reorder(values):
        return [values[j] for j in order]+list(values[11:])

    def encode(values):
        return initializer(reorder(values))

    folded = [f"{w*(2-q)%R}u" for w, q in zip(plan.weights, FIELDS, strict=True)]
    cancel = [center(-plan.radix, q) for q in FIELDS]
    raw = plan.raw.copy()
    assert 0 <= source_count <= 7
    if aligned:
        for j in order[4:4+source_count]:
            raw[j] = plan.previous[j]
        for j in order[4+source_count:]:
            raw[j] = center(plan.u*raw[j], FIELDS[j])
    values = [encode(v) for v in (FIELDS, plan.weights, folded, raw, cancel)]
    values += [initializer(["false"]*11), initializer(order)]
    high, low = map(list, zip(*plan.slope, strict=True))
    frac_high, frac_low = zip(*plan.fraction, strict=True)
    last = high[-1]
    high[-1] = 0
    rows = [row(reorder(plan.rows[j])) for j in order]
    if aligned:
        for i, j in enumerate(order[4:], 4):
            coefficients = plan.short_rows[j]
            if i >= 4+source_count:
                coefficients = [*coefficients, center(plan.a*(plan.t//FIELDS[j]), FIELDS[j])]
            rows[i] = row(coefficients, 4)
    values += [str(plan.reciprocal), f"{last}LL", row(reorder(high), 10),
               row(reorder(low)), row(reorder(frac_high)), row(reorder(frac_low)),
               initializer(rows)]
    if aligned:
        values += [str(plan.d), row(reorder(plan.r))]
    return f"""template<>
DITHER_STEP constexpr Plan parameters<{plan.a}>() {{
    return {initializer(values)};
}}
"""


def source(aligned, shuffle):
    code = signed_source((ROOT/KERNEL).read_text(), False)
    code = _replace(code, "S parity[12];", "U index[fields];")
    code = _replace(code, "src[j*n+i]", "src[p.index[j]*n+i]")
    code = _replace(code, "dst[j*n+i]", "dst[p.index[j]*n+i]")
    if not aligned:
        return code
    code = _replace(code, "matrix[fields];", "matrix[fields];\n    U d;\n    Row remainder;")
    code = _replace(code, "    I common;", "    I common, subtotal;")
    code = _replace(code, "    S z[fields];", "    S z[fields], source[7];")
    code = _replace(code, "    x.common = 0;", "    x.common = x.subtotal = 0;")
    code = _replace(code, "for (int k=0; k<10; k+=2) x.common += I(x.t[k])*x.t[k+1];",
                    """for (int k=0; k<10; k+=2) {
            x.common += I(x.t[k])*x.t[k+1];
            if (k==2) x.subtotal = x.common;
        }""")
    start = code.index("    Quotient result;")
    end = code.index("    return result;", start)
    code = code[:start]+CORRECTION+code[end:]
    start = code.index("        const I value = I(x.t[j])")
    end = code.index("        const S word =", start)
    code = code[:start]+EMIT+code[end:]
    start = code.index("    __syncthreads();", code.index("words[j][lane] = z.z[j]"))
    end = code.index("    #pragma unroll", code.index("    Quotient prev;", start))
    transfer = (WRITE_WARP if shuffle else WRITE)+"    __syncthreads();\n    Quotient prev;\n"
    transfer += (READ_WARP if shuffle else READ)+"    if (lane<2 || pos>=size) return;\n"
    return code[:start]+transfer+code[end:]


def oracle(plan, order):
    code = host_check(False)
    code = _replace(code, "const Z base = "+"*".join(["(Z(PACKED_D)<<8)"]*4)+";",
                    'const Z base("'+str(plan.radix)+'");\nconst Z scale[] = '+
                    initializer(f'Z("{v}")' for v in plan.factor)+";")
    code = _replace(code, "c*factor(q,5)", "c*scale[j]*scale[j]*factor(q,5)")
    code = _replace(code, "(Z(word)<<64)-digit", "(Z(word)<<64)-scale[j]*digit")
    # An S field determines whether the fixed-point rounding differs from
    # the exact one by a unit. Check all four full rows and all output planes.
    code = _replace(code, "        const U residue = mod((Z(chosen.z[0])<<32)-z,primes[0]);",
                    """        constexpr auto plan = parameters<A>();
        const U first = primes[plan.index[0]];
        const U residue = mod((Z(chosen.z[0])<<32)-z,first);""")
    code = code.replace("residue == primes[0]-1", "residue == first-1")
    code = _replace(code, """        for (int j=0; j<fields; ++j)
            assert(mod((Z(chosen.z[j])<<32)-z,primes[j]) == 0);""",
                    """        for (int j=0; j<4; ++j)
            assert(mod((Z(chosen.z[j])<<32)-z,primes[plan.index[j]]) == 0);""")
    code = _replace(code, "coeff[0]*factor(primes[0],5)",
                    "coeff[0]*scale[0]*scale[0]*factor(primes[0],5)")
    assert plan.factor[order[0]] == 1
    return code


def layout():
    blocks = (N+253)//254
    assert blocks == 8257
    for block in (0, 1, blocks-1):
        positions = [(254*block+lane-2) % N for lane in range(256)]
        written = [positions[k] for k in range(31, 256, 32)]
        for lane in range(2, 256):
            pos = 254*block+lane-2
            if pos >= N:
                break
            prior = positions[lane-1] if lane % 32 else written[lane//32-1]
            assert prior == (pos-1) % N and positions[lane-2] == (pos-2) % N
    assert 0 < N-254*(blocks-1) < 254


def compile_oracle(folder, plan, order, extra_checks=""):
    src = folder/"check.cpp"
    checks = oracle(plan, order)
    if extra_checks:
        checks = _replace(checks, "int main() {", extra_checks+"\nint main() { check_records();")
    src.write_text(checks)
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, "-I", ROOT,
         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib", src,
         "-lgmpxx", "-lgmp", "-o", folder/"check"], timeout=30, check=True)
    run([folder/"check"], timeout=15, check=True)


def study(folder):
    layout()
    (folder/"cuda_runtime.h").write_text(RUNTIME+SHUFFLE)
    left, right = axes()
    control = 9_094_660_608
    lanes = 8257*256
    assert control == (1128+2940+1111)*11*(N//16)+770*lanes
    for i in (0, -1):
        _, a, x = left[i]
        _, b, y = right[i]
        group = tuple(sorted(a+b))
        order = list(group)+[j for j in range(11) if j not in group]
        cases = [Aligned(group, x*y, mult) for mult in (1, 3)]
        ordinary = [SignedCarry(p.radix, p.a) for p in cases]
        for mode in ("ordinary", "shared", "warp"):
            compressed = mode != "ordinary"
            plans = cases if compressed else ordinary
            (folder/PLAN).write_text("".join(specialization(p, order, compressed) for p in plans))
            (folder/KERNEL).write_text(source(compressed, mode == "warp"))
            if mode == "shared":
                compile_oracle(folder, cases[0], order)
                print("Grid endpoint, GMP/UBSan coefficients", i, 8192)
            results = {}
            for name, ops in kernels(folder, CARRY):
                assert ops["bar.sync"] == 2
                assert sum(v for key, v in ops.items() if key.startswith("shfl.")) == 7*(mode == "warp")
                mult = next(v for v in (1, 3) if f"Li{v}E" in name)
                results[mult] = sum(ops.values())
            assert set(results) == {1, 3}
            for mult, count in results.items():
                saving = (770-count)*lanes
                print(i, mode, mult, count, control-saving, round(100*saving/control, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the host and virtual device checks")
    with TemporaryDirectory() as tmp:
        study(Path(tmp))
