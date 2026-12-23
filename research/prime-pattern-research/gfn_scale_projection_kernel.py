"""Generate and check the one-word predecessor on the same signed carry inputs."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_dither_columns_ptx import CARRY, ROOT, RUNTIME, kernels
from gfn_dither_device import initializer, row
from gfn_five_sources import _replace
from gfn_pair_kernel import AXES, KERNEL, PLAN, host_check, signed_source, specialization
from gfn_scale_projection import FIELDS, Q, R, SignedCarry, nearest

OFFSET = -411
DENOMINATOR = (1 << 60)+OFFSET*R


def compact_plan(d, a, shift=8):
    c = (d << shift)**4
    plan = SignedCarry(c, a)
    source = specialization(d, a, shift=shift)
    old_hi, old_lo = map(list, zip(*plan.slope, strict=True))
    last = old_hi[-1]
    old_hi[-1] = 0
    old = [str(plan.reciprocal), f"{last}LL", row(old_hi, 10), row(old_lo)]
    weights = [nearest(DENOMINATOR, q) for q in FIELDS]+[0]
    # Entry ten is a singleton. It can exceed 2^30 without a paired addition.
    cross = sum(weights[i]*weights[i+1] for i in range(0, 10, 2))
    assert max(weights[:10]) < 1 << 30 and max(weights) < 1 << 31 and cross < 1 << 63
    factor = nearest(a*Q << 76, DENOMINATOR*c*c)
    assert 0 < factor < R
    new = [f"{factor}u", initializer([initializer(weights), f"{cross}LL"])]
    return _replace(source, ", ".join(old), ", ".join(new))


def compact_source(source):
    """Adapt the generated signed path, leaving its two-halo contract intact."""
    source = _replace(source, """    S reciprocal;
    I high_slope;
    Row slope_hi, slope_lo, frac_hi, frac_lo, matrix[fields];""",
                      """    U scale;
    Row slope_hi, frac_hi, frac_lo, matrix[fields];""")
    source = _replace(source, "    I hi, lo;", "    I hi;")
    source = _replace(source, "    x.t[11] = -high(S((top+p.high_slope/2)>>24),p.reciprocal);",
                      "    x.t[11] = -S((top+(I(1)<<59))>>60);")
    source = _replace(source,
                      "    return {top+x.t[11]*p.high_slope,dot<Paired>(x.t,p.slope_lo,x.common)};",
                      f"""    const S upper = x.t[11]*{DENOMINATOR >> 32};
    return {{top+I(upper)*4294967296LL}};""")
    source = _replace(source, """    const I high_part = dot<Paired>(x.t,p.frac_hi,x.common)
                      + (i ? prev.hi : -prev.hi)+(I(draw)<<14);
    const I low_part = dot<Paired>(x.t,p.frac_lo,x.common)+(i ? prev.lo : -prev.lo);""",
                      """    const I v = i ? prev.hi : -prev.hi;
    const I scaled = (v>>32)*I(p.scale)+I((W(U(v))*p.scale)>>32);
    const I high_part = dot<Paired>(x.t,p.frac_hi,x.common)+(scaled>>14)+(I(draw)<<14);
    const I low_part = dot<Paired>(x.t,p.frac_lo,x.common);""")
    source = _replace(source, "    __shared__ I hi[threads], lo[threads];",
                      "    __shared__ I hi[threads];")
    source = _replace(source, "    lo[lane] = slope.lo;\n", "")
    return _replace(source, "{hi[previous],lo[previous]}", "{hi[previous]}")


def check(folder, d):
    original = host_check(False)
    modified = _replace(original, """        const Z error = (numerator-z*denominator)<<19;
        assert(-denominator < error && error < (denominator<<19)+denominator);""",
                        """        const int width = product <= 11200*base*base ? 2 : 4;
        const Z error = (numerator-z*denominator)<<16;
        assert(-width*denominator < error && error < (denominator<<16)+width*denominator);""")
    src = folder/"check.cpp"
    src.write_text(modified)
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", f"-DPACKED_D={d}u",
         "-I", folder, "-I", ROOT, "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         src, "-lgmpxx", "-lgmp", "-o", folder/"check"], timeout=30, check=True)
    run([folder/"check"], timeout=15, check=True)
    print("D, GMP positions across multipliers", d, 8192)


def count(folder, d):
    results = {}
    for name, ops in kernels(folder, CARRY, f"-DPACKED_D={d}u"):
        a = next(i for i in (1, 3) if f"Li{i}E" in name)
        assert ops["bar.sync"] == 2
        assert ops["ld.shared.b32"] == ops["st.shared.b32"] == 11
        results[a] = sum(ops.values()), ops["ld.shared.b64"], ops["st.shared.b64"]
    assert sorted(results) == [1, 3]
    return results


def compare(folder):
    (folder/"cuda_runtime.h").write_text(RUNTIME)
    source = signed_source((ROOT/KERNEL).read_text(), False)
    for d in AXES:
        (folder/KERNEL).write_text(source)
        (folder/PLAN).write_text(specialization(d, 1)+specialization(d, 3))
        before = count(folder, d)
        (folder/KERNEL).write_text(compact_source(source))
        (folder/PLAN).write_text(compact_plan(d, 1)+compact_plan(d, 3))
        check(folder, d)
        after = count(folder, d)
        for a in (1, 3):
            print("D, multiplier, old/new instructions, 64-bit loads and stores", d, a, before[a], after[a])
            assert after[a][0] < before[a][0]
            assert before[a][1:] == (2, 2) and after[a][1:] == (1, 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    with TemporaryDirectory() as tmp:
        compare(Path(tmp))
