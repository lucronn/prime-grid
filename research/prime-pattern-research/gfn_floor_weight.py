"""Test two floor products in the last inverse join for the signed octet carry."""

from fractions import Fraction
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_ring_split_t4 as split
import gfn_warp_floor as floor
from gfn_byte_scale_transform import CHECK
from gfn_dither_columns_ptx import CARRY, kernel_bodies
from gfn_dither_device import initializer, row
from gfn_five_sources import _replace
from gfn_grid_t4 import CASES
from gfn_inverse_scale import fourth_root
from gfn_pair_envelope import (COFACTORS, DELTA, FIELDS, GUARD, LARGE, N, Q, R, SCALE,
                               SMALL, SPLIT, UNIT, SignedCarry, center, dot, nearest)
from gfn_pair_kernel import KERNEL, PLAN, host_check
from gfn_ring_banks import STUB, UNIT as RING


def factors(q, m):
    scale = R**5*pow(m*(N//8), -1, q)
    return scale % q, scale*fourth_root(q) % q


def intervals():
    # Last join inputs lie in (-q/4,5q/4), hence |sum-q| and |delta| < 3q/2.
    # The error of the stored root quotient is |center(R*w,q)|/q.
    return tuple(tuple(3*q*abs(center(R*w, q))//(2*R) for w in factors(q, m))
                 for q, m in zip(FIELDS, COFACTORS, strict=True))


def bounds():
    assert 10953*LARGE**2 < Q < 21216*SMALL**2
    assert 7*max(FIELDS) < 2*R
    # For each logical index all eleven words are in the same half.
    raw = []
    centered = []
    for errors in zip(*intervals(), strict=True):
        words = [q+e for q, e in zip(FIELDS, errors, strict=True)]
        total = sum(Fraction(w, q) for w, q in zip(words, FIELDS, strict=True))
        assert total < 13
        raw.append(sum(words)+13)
        centered.append(sum(q//2+1+e for q, e in zip(FIELDS, errors, strict=True))+13)
        common = sum(words[k]*words[k+1] for k in range(0, 10, 2))+13*words[-1]
        assert common < 1 << 63
        assert max(words)+max(FIELDS)//2 < R//2
        print("Half, mass, ratio, common, peak word", len(raw)-1, raw[-1],
              float(total), common, max(words))
    mass, shifted = max(raw), max(centered)
    assert Fraction(mass, SCALE) < DELTA
    ceiling = 64000*UNIT
    top = 13*ceiling+mass
    biased = top+ceiling//2+(1 << 28)
    error = Fraction(mass+(1 << 28)+2, 10953*UNIT)+Fraction(biased, 1 << 61)
    assert error < Fraction(1, 2)-GUARD and (biased >> 28) < R//2
    assert nearest(1 << 60, 10953*UNIT) < R//2
    # Include the previous slope, draw and signed low-word correction.
    high = mass*(UNIT//2+1)+top+13*ceiling+UNIT+mass+1
    assert high < 1 << 63 and mass*SPLIT < 1 << 63
    correction = high//UNIT+1
    peak = 0
    for q, errors in zip(FIELDS, intervals(), strict=True):
        assert mass*(q//2)+correction < 1 << 63
        # Each adjusted cross is bounded by the six pair products and
        # the eleven half-field offsets, plus one signed field constant.
        assert 6*(q//2)**2+(1+sum(p//2 for p in FIELDS))*(q//2) < 1 << 63
        numerator = (shifted+1)*(q//2)+correction
        z = (numerator+R//2*q)//R
        assert z < R//2
        assert (q+max(errors))*(q//2)+z*(1+q//2) < R//2*q
        peak = max(peak, z)
    print("Adjusted mass, lift error, rounding error, correction, peak z",
          shifted, float(error), mass/SCALE, correction, peak)


def transform(source):
    """Reuse the two padding slots before the inverse roots for Base 32."""
    cases = []
    for q, m in zip(FIELDS, COFACTORS, strict=True):
        low, high = factors(q, m)
        cases.append(f"        case {q}u: low = {low}; high = {high}; break;")
    source = _replace(source, "    for (int i=0; i<10*deep; ++i) {", """    static_assert(inverse_start(32)-length>=8);
    U low, high;
    switch (q) {
"""+"\n".join(cases)+"""
        default: throw std::invalid_argument("unknown weighted field");
    }
    bank->inverse[6] = oriented::encode(low,q);
    bank->inverse[7] = oriented::encode(high,q);
    for (int i=0; i<10*deep; ++i) {""")
    source = _replace(source, "bool swap, bool direct, bool cheap) {",
                      "bool swap, bool direct, bool cheap, const Bank* table) {")
    # Explicit fields preserve vector loads and one 32-bit high product per root.
    source = _replace(source, "Last ? oriented::reduce(sum,q)",
                      "Last ? floor_times(sum,{table->inverse[6].value,table->inverse[6].quotient},q)")
    source = _replace(source, "Last ? oriented::times(delta,root,q)",
                      "Last ? floor_times(delta,{table->inverse[7].value,table->inverse[7].quotient},q)")
    for shift in ("depth", "Depth"):
        anchor = f"join<Base==1>(a,b,w,q,swap,direct,{shift}&1)"
        source = _replace(source, anchor, anchor[:-1]+",table)")
    return source


def carry(source):
    source = _replace(source, "recover(src[j*n+i],p.weights[j],p.folded[j],p.q[j])",
                      "S(src[j*n+i])")
    source = _replace(source, "(top+p.high_slope/2)>>24", "(top+p.high_slope/2)>>28")
    # Match the paired offset in the optional dense host control.
    return _replace(source, "        return value;\n    }\n}", """        I offset = row.cross;
        for (int k=0; k<Count; k+=2) offset -= I(row.a[k])*row.a[k+1];
        return value-offset;
    }
}""")


def corrected_row(values, q, *, shift=0):
    # The adjustment is an integral multiple of the output modulus.
    bias = dot([p//2 for p in FIELDS], values[:-1])
    cross = sum(values[i]*values[i+1] for i in range(0, 12, 2))
    updated = cross + bias - center(bias, q) + shift*values[-1]
    assert abs(updated) < 1 << 63
    return initializer([initializer(values), f"{updated}LL"])


def parameters(original, radix):
    for a in (1, 3):
        plan = SignedCarry(radix, a)
        scale = plan.high[-1]
        reciprocal = nearest(1 << 60, scale)
        original = _replace(original, f"{plan.reciprocal}, {scale}LL", f"{reciprocal}, {scale}LL")
        rows = [corrected_row(r, q) for r, q in zip(plan.rows, FIELDS, strict=True)]
        original = _replace(original, initializer(map(row, plan.rows)), initializer(rows))
    return original


def allowances():
    return "constexpr int extra[][2] = "+initializer(initializer(x) for x in intervals())+";\n"


def physical(folder):
    """Reuse the independent full-length ramp oracle at the original digit scale."""
    host = floor.vector.host_source(floor.octet.host_source()).split("#ifdef DITHER_COMBINED")[0]
    roots = initializer(pow(R, -2, q) for q in FIELDS)
    constants = ("constexpr int factors[] = "+initializer([1]*len(FIELDS))+";\n"
                 f"constexpr int roots_in[] = {roots};\n"+allowances())
    check = _replace(CHECK, "assert(0<lambda && 2*lambda<q);", "assert(0<lambda && lambda<q);")
    check = _replace(check, "assert(lambda*lambda%q*divisor%q*(size/8)%q == (int64_t(1)<<32)%q);",
                     "assert(lambda*((int64_t(1)<<32)%q)%q*((int64_t(1)<<32)%q)%q==1);")
    check = _replace(check, "assert(-q<=word && word<=q);", """const int e = extra[j][i>=size/2];
                assert(-e<=word && word<=q+e);""")
    binary = folder/"physical"
    run([*floor.quartet.COMPILER, "-I", folder, "-I", floor.rounded.ROOT,
         "-x", "c++", "-", "-o", binary], input=host+constants+check, cwd=folder,
        text=True, check=True, timeout=40)
    run([binary], check=True, timeout=60)


def guard(folder, point, *, compact=False):
    """Use GMP and both carry implementations with arbitrary legal representatives."""
    shift, d, _ = CASES[point]
    source = host_check(False).replace("Z(PACKED_D)<<8", f"Z(PACKED_D)<<{shift}")
    start = source.index("U factor(")
    end = source.index("// Synthesize coefficients", start)
    source = source[:start]+allowances()+"""U factor(U q, int) {
    W cofactor = 1;
    for (U p : primes) if (p!=q) cofactor = cofactor*p%q;
    return dither_ntt::detail::power(U(cofactor),q-2,q);
}

"""+source[end:]
    source = _replace(source, "src.words[j*n+i] = (random_word()&1) ? x-q : x;",
                      """const U e = U(extra[j][i>=n/2]);
                const bool change = c==0 || (random_word()&1);
                U t = x;
                if (change && x<=e) t += q;
                if (change && x>=q-e) t -= q;
                src.words[j*n+i] = t;""")
    if compact:
        source = _replace(source, """        const Z error = (numerator-z*denominator)<<19;
        assert(-denominator < error && error < (denominator<<19)+denominator);""",
                          """        const int width = product <= 11200*base*base ? 2 : 4;
        const Z error = (numerator-z*denominator)<<16;
        assert(-width*denominator < error && error < (denominator<<16)+width*denominator);""")
    binary = folder/"guard"
    run([*floor.quartet.COMPILER, f"-DPACKED_D={d}UL", "-I", folder, "-I", floor.rounded.ROOT,
         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib", "-x", "c++", "-",
         "-lgmpxx", "-lgmp", "-o", binary], input=source, cwd=folder,
        text=True, check=True, timeout=40)
    run([binary], check=True, timeout=30)
    print(point, "GMP guarded coefficients across both multipliers", 2*4096)


def counts(folder):
    # Compile the ordinary exit and both cooperative kernels together.
    text = CARRY+RING+RING.replace(split.KERNEL, split.rows.ROWS).replace("ring::", "split::")
    result = {}
    for name, body, ops in kernel_bodies(folder, text):
        if "pipeline" in name:
            kind = "split" if "5split" in name else "ring"
        elif "dither_carry" in name:
            kind = "carry"
        elif "middle" in name:
            kind = "middle"
        else:
            kind = "inverse" if "ILb1" in name else "forward"
        label = (kind, int(name.split("Li")[1][0])) if kind in ("carry", "ring", "split") else kind
        assert label not in result
        sync = (ops["bar.sync"], ops["bar.warp.sync"], body.count("barrier.sync "))
        result[label] = sum(ops.values()), sync
    return result


def compiler(folder, point):
    shift, d, _ = CASES[point]
    files = split.Trial.payload()
    files[PLAN] = floor.quartet.plan(d, shift, omitted_scale=4)
    for name, text in files.items():
        if name.endswith((".h", ".cuh")):
            (folder/name).write_text(text)
    (folder/"cuda_runtime.h").write_text(floor.RUNTIME+floor.WARP+floor.EXTRA)
    (folder/"cooperative_groups.h").write_text(STUB)
    before = counts(folder)
    (folder/split.LAYOUT).write_text(transform(files[split.LAYOUT]))
    (folder/KERNEL).write_text(carry(files[KERNEL]))
    (folder/PLAN).write_text(parameters(files[PLAN], (d << shift)**4))
    after = counts(folder)
    assert set(before) == set(after) and len(before)==9
    for label, (reference, barriers) in before.items():
        count, modified_barriers = after[label]
        assert barriers == modified_barriers
        if label in ("forward", "middle"):
            assert reference == count
        else:
            assert count < reference
        print(point, label, "virtual instructions", reference, count, "barriers", barriers)
    for a in (1, 3):
        for launches in (8257*256, N):
            totals = []
            for result in (before, after):
                columns = sum(result[key][0] for key in ("forward", "middle", "inverse"))
                totals.append(columns*len(FIELDS)*(N//16)+result["carry", a][0]*launches)
            print(point, a, "carry lanes, whole-step proxy, reduction %",
                  launches, *totals, 100*(1-totals[1]/totals[0]))
            assert totals[1] < totals[0]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable signed arithmetic checks")
    bounds()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for point in ("one", "four"):
            compiler(folder, point)
            guard(folder, point)
        physical(folder)
