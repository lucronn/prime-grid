"""Generate and check three carry paths for the five-factor octet."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_aligned_octet_carry import FiveField, R, choose, examples, ranges
from gfn_aligned_round import banks, record_check, vector_transfer
from gfn_dither import center
from gfn_dither_columns_ptx import CARRY, ROOT, RUNTIME, kernels
from gfn_dither_device import initializer, row
from gfn_five_sources import _replace
from gfn_pair_kernel import AXES, FIELDS, KERNEL, PLAN, host_check, signed_source, specialization
from gfn_ring_arithmetic import BASE, packed_carry, parameters
from gfn_scale_projection_kernel import DENOMINATOR, compact_plan, compact_source


SIGNED = signed_source((ROOT / KERNEL).read_text(), False)
PACKED = packed_carry(compact_source(SIGNED))
LANES = 8257 * 256
PAIRED = 9_094_660_608
OCTET = 8_838_021_632
MODES = ("full", "local", "forward")


def slope_row(weights, pairs):
    cross = sum(weights[i] * weights[i + 1] for i in range(0, 2 * pairs, 2))
    assert cross < 1 << 63 and max(weights) < 1 << 31
    return initializer([initializer(weights), f"{cross}LL"])


def plan_text(p, mode):
    # Move the star into slot 5 so the six T terms form three whole pairs.
    def permute(values):
        return values[:5] + [values[11]] + values[5:11]

    folded = [f"{w * (2 - q) % R}u" for w, q in zip(p.weights, p.fields, strict=True)]
    cancel = [center(-p.base, q) for q in p.fields]
    raw = p.raw if mode != "forward" else p.raw[:5] + p.previous
    values = [initializer(v) for v in (p.fields, p.weights, folded, raw, cancel)]
    values += [initializer(p.diagonal), f"{p.factor}u", str(p.b >> 32),
               slope_row(p.high[:5], 1), slope_row(p.high[5:], 3)]
    matrix = [row(permute(r)) for r in p.full[:5]]
    if mode == "full":
        matrix += [row(permute(r)) for r in p.full[5:]]
        values += [row(permute(p.high_frac + [p.a * (1 << 21)] * 7)),
                   row(permute(p.low_frac + [0] * 7))]
    else:
        matrix += [row(r, 6) for r in p.short]
        values += [row(p.high_frac, 4), row(p.low_frac, 4)]
    values.append(initializer(matrix))
    return f"""template<>
DITHER_STEP constexpr Plan parameters<{p.a}>() {{
    return {initializer(values)};
}}
"""


LIFT = """
    const I first = Paired ? I(x.t[0])*x.t[1] : 0;
    I tail = 0;
    if constexpr (Paired) {
        #pragma unroll
        for (int j=6; j<12; j+=2) tail += I(x.t[j])*x.t[j+1];
    }
    const I top = dot<Paired,2>(x.t,p.slope_hi,first)
                + I(x.t[2])*p.slope_hi.a[2] + I(x.t[3])*p.slope_hi.a[3]
                + I(x.t[4])*p.slope_hi.a[4] + dot<Paired,6>(x.t+6,p.tail,tail);
    x.t[5] = -S((top+(I(1)<<59))>>60);
    x.subtotal = Paired ? first+I(x.t[2])*x.t[3] : 0;
    x.common = Paired ? x.subtotal+I(x.t[4])*x.t[5]+tail : 0;
    const S upper = x.t[5]*p.denominator;
"""


SHORT = """
    const I sum = I(x.t[6]+x.t[7])+I(x.t[8]+x.t[9])+I(x.t[10]+x.t[11])+x.t[5];
    const I total = Multiplier*sum;
    const S integral = S((total+256)>>9);
    const S delta = S(total-I(integral)*512);
    const I high_part = dot<Paired,4>(x.t,p.frac_hi,x.subtotal)+I(x.t[4])*p.frac_hi.a[4]
                      + I(delta)*(1<<21)+(scaled>>17)+(I(draw)<<14);
    const I low_part = dot<Paired,4>(x.t,p.frac_lo,x.subtotal)+I(x.t[4])*p.frac_lo.a[4];
    const S small = S((high_part+(low_part>>24))>>30);
    const S full = small+integral;
    S terms[6] = {x.t[0],x.t[1],x.t[2],x.t[3],x.t[4],delta};
    const I common = Paired ? x.subtotal+I(x.t[4])*delta : 0;
    Quotient result;
    #pragma unroll
    for (int j=0; j<5; ++j) {
        const I value = dot<Paired>(x.t,p.matrix[j],x.common)+full;
        result.z[j] = montgomery(value,p.q[j],false);
    }
    #pragma unroll
    for (int j=5; j<fields; ++j) {
        const I reduced = dot<Paired,6>(terms,p.matrix[j],common)+small;
        const I value = reduced+I(x.t[j+1])*p.diagonal[j-5];
        result.z[j] = montgomery(value,p.q[j],false);
    }
"""


FORWARD = """
        I value;
        if (j<5) {
            value = I(x.t[j])*p.raw[j]+(i ? prev.z[j] : -prev.z[j]);
        } else {
            const I prior = I(prev.source[j-5])*p.raw[j]+prev.z[j];
            value = I(current.z[j])*p.cancel[j]+(i ? prior : -prior);
        }
"""


def generate(mode):
    code = _replace(PACKED, "c*(n/2)/R^5", "c*(n/8)/R^5")
    code = _replace(code, "    bool recenter[fields];\n    S parity[12];", "    S diagonal[6];")
    code = _replace(code, "    Row slope_hi,", "    S denominator;\n    Row slope_hi, tail,")
    code = _replace(code, "    I common;", "    I common, subtotal;")
    code = _replace(code, "x.t[j] = recover", "x.t[j+(j>=5)] = recover")
    start = code.index("    x.common = 0;")
    end = code.index("    return {S((top", start)
    code = code[:start] + LIFT + code[end:]
    code = _replace(code, "p.recenter[j]", "false")
    if mode != "full":
        start = code.index("    const I high_part =")
        end = code.index("    return result;", start)
        code = code[:start] + SHORT + code[end:]
    if mode != "forward":
        return _replace(code, "I(x.t[j])*p.raw[j]", "I(x.t[j+(j>=5)])*p.raw[j]")

    code = _replace(code, "    S z[fields];", "    S z[fields], source[6];")
    code = _replace(code, "const I value = reduced+I(x.t[j+1])*p.diagonal[j-5];",
                    "result.source[j-5] = x.t[j+1];\n        const I value = reduced;")
    start = code.index("        const I value = I(x.t[j])")
    end = code.index("        const S word =", start)
    return code[:start] + FORWARD + code[end:]


def oracle(p, mode, code):
    check = host_check(False)
    check = _replace(check, "*".join(["(Z(PACKED_D)<<8)"] * 4), f'Z("{p.base}")')
    check = _replace(check, initializer(FIELDS), initializer(p.fields))
    check = _replace(check, "W(size/2)", "W(size/8)")
    check = _replace(check, "u = uint16_t(random_word());", "u = uint16_t((random_word()&65528)+4);")
    check = _replace(check, "draws.front() = 0;", "draws.front() = 4;")
    check = _replace(check, "draws.back() = 65535;", "draws.back() = 65532;")
    check = _replace(check, """        const Z error = (numerator-z*denominator)<<19;
        assert(-denominator < error && error < (denominator<<19)+denominator);""",
                     """        const Z error = (numerator-z*denominator)<<16;
        assert(-4*denominator < error && error < (denominator<<16)+4*denominator);""")
    check = _replace(check, "const Z digit = A*coeff[i]+prev-base*carry[i];",
                     "const Z digit = A*coeff[i]+prev-base*carry[i];\n        assert(abs(digit)<=base);")
    if mode == "forward":
        check = _replace(check, """        for (int j=0; j<fields; ++j)
            assert(mod((Z(chosen.z[j])<<32)-z,primes[j]) == 0);""",
                         """        constexpr auto plan = parameters<A>();
        for (int j=0; j<fields; ++j) {
            Z restored = Z(chosen.z[j])<<32;
            if (j>=5) restored += Z(chosen.source[j-5])*plan.diagonal[j-5];
            assert(mod(restored-z,primes[j]) == 0);
        }""")
        transfers = record_check(PACKED, code, source_count=6)
        check = _replace(check, "int main() {", transfers + "\nint main() { check_records();")
    return check


def compile_check(folder, p, mode, code):
    src = folder / "check.cpp"
    src.write_text(oracle(p, mode, code))
    run(["clang++", "-std=c++17", "-O1", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, "-I", ROOT,
         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib", src,
         "-lgmpxx", "-lgmp", "-o", folder / "check"], timeout=30, check=True)
    run([folder / "check"], timeout=15, check=True)


def count(folder, code):
    (folder / KERNEL).write_text(code)
    counts = {}
    for name, ops in kernels(folder, CARRY):
        a = next(a for a in (1, 3) if f"Li{a}E" in name)
        assert ops["bar.sync"] == 2
        counts[a] = sum(ops.values())
    assert sorted(counts) == [1, 3]
    return counts


def incumbent(folder, d):
    (folder / PLAN).write_text("".join(specialization(d, a) for a in (1, 3)))
    assert count(folder, SIGNED) == {1: 770, 3: 770}
    old = []
    for a in (1, 3):
        radix = (d << 8)**4
        old.append(_replace(compact_plan(d, a), parameters(DENOMINATOR, radix, a),
                            parameters(BASE, radix, a)))
    (folder / PLAN).write_text("".join(old))
    return count(folder, vector_transfer(PACKED, False))


def survivor_examples():
    from gfn_aligned_octet_quota import population

    left, right, masks, lower, upper = population()
    live_rows = 0
    for mask in masks:
        live_rows |= mask
    chosen, worst = choose(lambda: (left, right), live_rows)
    lo, hi, weak = [], [], []
    for j, ((y, pair), mask) in enumerate(zip(right, masks, strict=True)):
        if mask:
            first = (mask & -mask).bit_length() - 1
            last = mask.bit_length() - 1
            lo.append((left[first][0] * y, first, j))
            hi.append((left[last][0] * y, last, j))
            weak.append((min(pair), first, j))
    worst_pair = next(j for j, mask in enumerate(masks) if mask >> worst & 1)
    assert min(lo)[0] == lower and max(hi)[0] == upper
    assert min(weak)[0] < min(q for _, triple in left for q in triple)
    cases = [min(lo), max(hi), min(weak), (0, worst, worst_pair)]
    assert len({(i, j) for _, i, j in cases}) == 4
    for _, i, j in cases:
        assert masks[j] >> i & 1
        print("Live row, pair, S", i, j, left[i][0] * right[j][0])
        yield left[i][1] + right[j][1], chosen[i]


def study(folder, small):
    banks()
    if small:
        from gfn_aligned_octet_shift import reduced_axes
        ranges(reduced_axes)
        cases = survivor_examples()
    else:
        ranges()
        cases = examples(*choose())
    (folder / "cuda_runtime.h").write_text(RUNTIME)
    controls = [incumbent(folder, d) for d in AXES]
    print("Packed incumbents", controls)
    for index, (group, denominator) in enumerate(cases):
        plans = [FiveField(group, denominator, a) for a in (1, 3)]
        results = {}
        for mode in MODES:
            code = generate(mode)
            (folder / PLAN).write_text("".join(plan_text(p, mode) for p in plans))
            packed = vector_transfer(code, mode == "forward", source_count=6)
            results[mode] = count(folder, packed)
            if not small or index < 2:
                compile_check(folder, plans[0], mode, code)
            if small:
                caps = {"full": (700, 701), "local": (650, 652), "forward": (641, 643)}
                assert all(results[mode][a] <= cap for a, cap in zip((1, 3), caps[mode], strict=True))
            print("Radix, implementation, instructions", index, mode, results[mode])
        for a in (1, 3):
            old = min(c[a] for c in controls)
            full = results["full"][a]
            for mode in MODES[1:]:
                trial = results[mode][a]
                assert trial < full
                same = OCTET + (full - 770) * LANES
                common = OCTET + (old - 770) * LANES
                new = OCTET + (trial - 770) * LANES
                print("Radix, multiplier, implementation, %, vs full, common, pair",
                      index, a, mode, *(round(100 * (1 - new / cost), 6)
                                        for cost in (same, common, PAIRED)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all validation checks")
    parser = ArgumentParser()
    parser.add_argument("--small", action="store_true", help="check 5,300-key survivors")
    with TemporaryDirectory() as tmp:
        study(Path(tmp), parser.parse_args().small)
