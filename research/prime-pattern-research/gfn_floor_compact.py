"""One-word internal carry for the two-product final inverse, with strict exits."""

from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_floor_weight as weighted
import gfn_floor_weight_chain as chain
from gfn_dither_columns_ptx import CARRY as LAUNCH, kernel_bodies
from gfn_dither_device import initializer, row
from gfn_five_sources import _replace
from gfn_grid_t4 import CASES
from gfn_pair_envelope import (
    COFACTORS, FIELDS, GUARD, LARGE, N, Q, R, SCALE, SMALL, SPLIT, TABLE, UNIT, SignedCarry,
    center, dot, nearest,
)
from gfn_ring_banks import EXTRA, KERNEL, RUNTIME, STUB, UNIT as COOPERATIVE, WARP
from gfn_ring_campaign_t4 import SPLIT as SPLIT_HEADER
from gfn_ring_interval_cost import EXPECTED, REFERENCE, prices
from gfn_ring_interval_t4 import configuration
from gfn_scale_projection import scalar_risk
from gfn_scale_projection_kernel import DENOMINATOR as B, compact_source
from gfn_scale_projection_ring import octet_plan, slim
from gfn_warp_calibrated_t4 import CARRY, PLAN

SHIFT = 6
WEIGHTS = [nearest(B, q) for q in FIELDS]
MIDPOINT = nearest(-sum(center(B, q) for q in FIELDS), 2)
OFFSET = SHIFT*B+MIDPOINT
HALVES = tuple(zip(*weighted.intervals(), strict=True))


def error_bound(b):
    # Center the aggregate reciprocal error around the midpoint t_j=q_j/2.
    remainder = [abs(center(b, q))*m for q, m in zip(FIELDS, COFACTORS, strict=True)]
    largest = max(dot([q+2*e for q, e in zip(FIELDS, extra, strict=True)], remainder)
                  for extra in HALVES)
    return Fraction(largest+Q, 2*b*Q)


def bounds():
    weighted.bounds()
    relative, best = min((error_bound((1 << 60)+u*R), u) for u in range(-4096, 4097))
    assert B == (1 << 60)+best*R
    assert abs(sum(s*q-B for s, q in zip(WEIGHTS, FIELDS, strict=True))-2*MIDPOINT) <= 1
    top_min = top_max = mass = negative = peak = 0
    h_range = set()
    for extra in HALVES:
        maximum = [q+e for q, e in zip(FIELDS, extra, strict=True)]
        mass = max(mass, sum(maximum)+13)
        for j in range(10):
            assert -extra[j]+WEIGHTS[j^1] >= 0
            peak = max(peak, maximum[j]+WEIGHTS[j^1])
        for signs in range(1 << len(FIELDS)):
            vector = [maximum[j] if signs >> j & 1 else -extra[j] for j in range(11)]
            top = dot(vector, WEIGHTS)-OFFSET
            assert abs(top-vector[10]*WEIGHTS[10]) < 1 << 63
            top_min, top_max = min(top, top_min), max(top, top_max)
            h = -((top+(1 << 59)) >> 60)
            h_range.add(h)
            assert abs(h) <= 7 and abs(h-SHIFT) <= 13
            assert abs(h*(B//R)) < R//2
            if top < 0:
                negative += 1
    assert 0 < negative < 4096 and R//2 <= peak < R
    assert -(1 << 63) < top_min and top_max+(1 << 59) < 1 << 63
    lift_error = relative+Fraction(max(-top_min, top_max)*abs(B-(1 << 60)), B << 60)
    assert lift_error+GUARD < Fraction(1, 2)
    limit = (1 << 59)+7*abs(B-(1 << 60))
    assert limit*1000 < 501*B
    factor = nearest(3*Q << 76, B*SMALL**2)
    assert factor < R and (limit//R+2)*factor < 1 << 63
    assert mass*(UNIT//2+1)+(limit*factor >> 46)+UNIT+mass+1 < 1 << 63
    assert mass*SPLIT < 1 << 63
    print("Best u, midpoint, relative and lift errors", best, MIDPOINT, float(relative), float(lift_error))
    print("Top extrema, h' extrema, maximum unsigned operand",
          top_min, top_max, min(h_range), max(h_range), peak)
    for ratio, width in ((11200, 2), (21216, 4)):
        error = (3*ratio*relative+Fraction(limit, 1 << 77)+Fraction(1, UNIT)
                 + Fraction(mass, 2*SCALE)+Fraction(3*Q, SMALL**2*(SMALL-1)))
        assert error*TABLE < width
        print("Ratio, projection width in draw units", ratio, float(error*TABLE))
    scalar_risk()


def cross(values):
    return dot(values[::2], values[1::2])


def parameter_text(d, shift):
    text, _ = octet_plan(d, shift)
    old = cross(WEIGHTS[:10])
    new = center(old+OFFSET, 1 << 64)
    assert old+OFFSET > 1 << 63 and new < 0
    assert text.count(f"{old}LL") == 2
    text = text.replace(f"{old}LL", f"{new}LL")
    for a in (1, 3):
        plan = SignedCarry((d << shift)**4, a)
        for values in zip(*plan.fraction, strict=True):
            adjusted = cross(values)+SHIFT*values[-1]
            assert abs(adjusted) < 1 << 63
            text = _replace(text, row(values), initializer([initializer(values), f"{adjusted}LL"]))
        rows = [weighted.corrected_row(r, q, shift=SHIFT)
                for r, q in zip(plan.rows, FIELDS, strict=True)]
        text = _replace(text, initializer(map(row, plan.rows)), initializer(rows))
    return text


def compact(source):
    source = compact_source(source)
    source = _replace(source, "recover(src[j*n+i],p.weights[j],p.folded[j],p.q[j])", "S(src[j*n+i])")
    # Only the top row has operands that exceed INT_MAX. They are positive.
    source = _replace(source, """            const S u = x[k]+row.a[k+1];
            const S v = x[k+1]+row.a[k];
            value += W(I(u)*v);""", """            if constexpr (Count==10) {
                const U u = U(x[k])+U(row.a[k+1]);
                const U v = U(x[k+1])+U(row.a[k]);
                value += W(u)*v;
            } else {
                const S u = x[k]+row.a[k+1];
                const S v = x[k+1]+row.a[k];
                value += W(I(u)*v);
            }""")
    # Dense host evaluation subtracts the same constant in wrapped arithmetic.
    return _replace(source, """        I value = 0;
        #pragma unroll
        for (int k=0; k<Count; ++k) value += I(x[k])*row.a[k];
        return value;""", """        W value = W(0)-W(row.cross);
        for (int k=0; k<Count; k+=2) {
            value += W(I(x[k])*row.a[k])+W(I(x[k+1])*row.a[k+1]);
            value += W(I(row.a[k])*row.a[k+1]);
        }
        return I(value);""")


def controls():
    # Exact zero has two possible representatives in each field. The unshifted
    # top overflows on all-positive q. The biased carry at zero must cancel.
    overflow = bad_shift = bad_product = 0
    for mask in range(2048):
        x = [q if mask >> i & 1 else 0 for i, q in enumerate(FIELDS)]
        unshifted = dot(x, WEIGHTS)
        overflow += unshifted > (1 << 63)-1
        top = unshifted-OFFSET
        h = -((top+(1 << 59)) >> 60)
        assert dot(x, COFACTORS)+(h-SHIFT)*Q == 0
        bad_shift += dot(x, COFACTORS)+h*Q != 0
        corrupted = x[-1]*WEIGHTS[-1]-cross(x[:10])-cross(WEIGHTS[:10])-OFFSET
        for k in range(0, 10, 2):
            corrupted += center(x[k]+WEIGHTS[k+1], R)*center(x[k+1]+WEIGHTS[k], R)
        bad_product += center(corrupted, 1 << 64) != top
    assert overflow and bad_shift and bad_product
    print("Unshifted overflow, missing six, wrong signed product", overflow, bad_shift, bad_product)


def generate(point):
    """Retarget only the octet layout and give internal carries a private plan."""
    shift, d, _ = CASES[point]
    trial = configuration(point)
    data = trial.payload()
    marker = "namespace oct_detail {"
    layout = weighted.split.LAYOUT
    first, second = data[layout].split(marker)
    data[layout] = first+marker+weighted.transform(second)
    data["gfn_inner_plan.h"] = parameter_text(d, shift)
    source = compact(data[CARRY]).replace("oct_carry", "inner_carry")
    data["gfn_inner_carry.cuh"] = _replace(source, PLAN, "gfn_inner_plan.h")
    data[CARRY] = weighted.carry(data[CARRY])
    data[PLAN] = weighted.parameters(data[PLAN], (d << shift)**4)
    for name in (KERNEL, SPLIT_HEADER):
        data[name] = slim(data[name], False).replace("oct_carry", "inner_carry")
        assert "inner_carry::lift" in data[name] and "oct_carry" not in data[name]
    return data, trial


def compiler(folder, point):
    data, trial = generate(point)
    for name, source in data.items():
        if name.endswith((".cuh", ".h")):
            (folder/name).write_text(source)
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    (folder/"cooperative_groups.h").write_text(STUB)
    flags = [flag for flag in trial.build("g++-13", False) if flag.startswith("-D")]
    launch = LAUNCH.replace("dither_carry", "oct_carry")
    inner = LAUNCH.replace("dither_carry", "inner_carry")
    rings = COOPERATIVE+COOPERATIVE.replace(KERNEL, SPLIT_HEADER).replace("ring::", "split::")
    columns = """
template __global__ void pair_transform::oct_detail::columns<false>(
    unsigned*,const unsigned*,const pair_transform::Bank*);
template __global__ void pair_transform::oct_detail::columns<true>(
    unsigned*,const unsigned*,const pair_transform::Bank*);
"""
    results = {}
    for name, body, ops in kernel_bodies(folder, launch+inner+rings+columns, *flags):
        if "pipeline" in name:
            kind = "split" if "5split" in name else "ring"
            assert ops["st.shared.b64"] == 3 and ops["ld.shared.b64"] == 2
            assert (ops["bar.sync"], ops["bar.warp.sync"], body.count("barrier.sync ")) == (
                (1, 1, 9) if kind == "split" else (7, 1, 0))
        elif "carry" in name:
            kind = "inner" if "inner_carry" in name else "exit"
            assert ops["bar.sync"] == 2
        elif "oct_detail" in name:
            kind = "middle" if "middle" in name else ("inverse" if "ILb1" in name else "forward")
        else:
            continue
        results.setdefault(kind, []).append(sum(ops.values()))
    print("Connected compiler", point, results)
    assert all(len(results[k]) == 2 and len(set(results[k])) == 1 for k in ("inner","exit","ring","split"))
    assert results["ring"][0] < 4223 and results["split"][0] < 3926
    assert results["inner"][0] < 725 and results["exit"] == [726, 726]
    assert results["forward"] == [1039] and results["middle"] == [2382] and results["inverse"] == [1015]
    return results["inner"][0]


def price(count):
    def savings(n):
        step = 11*(N//16)
        last = 8257*256
        before = n*(1039+2382+1022)*step + ((n-1)*N+last)*770
        after = n*(1039+2382+1015)*step + (n-1)*N*count + last*726
        return Decimal(before-after)/before
    with localcontext() as ctx:
        ctx.prec = 60
        mixed, plain, draw, export = REFERENCE
        primary, secondary = savings(1584), savings(1537)
        old = prices(*REFERENCE)
        assert tuple(round(x, 6) for x in old) == EXPECTED
        new = prices(mixed*(1-primary), plain*(1-secondary), draw, export)
        print("Mixed and plain proxy savings in %", round(primary*100, 8), round(secondary*100, 8))
        for x, y in zip(old, new, strict=True):
            print("If proportional, T4-years, difference, percent and speedup",
                  round(y, 6), round(x-y, 6), round(100*(1-y/x), 6), round(x/y, 8))


def replay(point, folder):
    shift, d, _ = CASES[point]
    files = weighted.split.Trial.payload()
    inner = compact(files[weighted.KERNEL]), parameter_text(d, shift)
    (folder/weighted.KERNEL).write_text(inner[0])
    (folder/weighted.PLAN).write_text(inner[1])
    weighted.guard(folder, point, compact=True)
    chain.check(folder, point, inner=inner)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable projection checks")
    bounds()
    controls()
    counts = set()
    with TemporaryDirectory() as temp:
        for point in CASES:
            counts.add(compiler(Path(temp), point))
            replay(point, Path(temp))
    count, = counts
    price(count)
