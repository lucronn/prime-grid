"""Static cooperative-boundary test plus an independent octet seam oracle."""

from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

from gfn_dither_columns_ptx import kernel_bodies
from gfn_five_sources import _replace
from gfn_grid_t4 import CASES
from gfn_ring_banks import (EXTRA, KERNEL, ROWS, RUNTIME, STUB, TILES, UNIT, WARP,
                            configuration, offsets, revised, wavefronts)
from gfn_ring_sustained_t4 import SEGMENT
from gfn_scale_projection import (COFACTORS, FIELDS, GUARD, N, Q, R, SCALE, SPLIT, TABLE,
                                  SignedCarry, center, dot, montgomery, nearest, slope_word)
from gfn_scale_projection_kernel import DENOMINATOR, compact_plan, compact_source
from gfn_warp_calibrated_t4 import CARRY
from gfn_warp_quartet import recovery_pair


def octet_plan(d, shift):
    c = (d << shift)**4
    weights = SignedCarry(c, 1).weights
    updated = [center(4*w, q) for w, q in zip(weights, FIELDS, strict=True)]
    for w, q, m in zip(updated, FIELDS, COFACTORS, strict=True):
        assert (w*m*(N//8)-R**6) % q == 0
        assert (w*m*(N//2)-R**6) % q != 0
    data = "".join(_replace(compact_plan(d, a, shift), recovery_pair(weights), recovery_pair(updated))
                   for a in (1, 3))
    return data, updated


def seam_check(c, a, recovery, rng):
    plan = SignedCarry(c, a)
    weights = [nearest(DENOMINATOR, q) for q in FIELDS]
    factor = nearest(a*Q << 76, DENOMINATOR*c*c)
    widths = 2 if Q <= 11200*c*c else 4
    fractions = [hi*SPLIT+lo for hi, lo in plan.fraction]
    scales = [N//8*pow(R, -5, q) % q for q in FIELDS]
    limit = int(GUARD*Q)
    inputs = [-limit, 0, limit]+[rng.randint(-limit, limit) for _ in range(128)]
    records = []
    damaged = 0
    for x in inputs:
        raw = [x*s % q-rng.randrange(2)*q for s, q in zip(scales, FIELDS, strict=True)]
        words = [montgomery(v*w, q) for v, w, q in zip(raw, recovery, FIELDS, strict=True)]
        top = dot(words, weights)
        h = (top+(1 << 59)) >> 60
        assert dot(words, COFACTORS)-h*Q == x
        damaged += montgomery(raw[0]*plan.weights[0], FIELDS[0]) % FIELDS[0] != words[0] % FIELDS[0]
        records.append(([*words, -h], top-h*DENOMINATOR))
    assert damaged

    def quotient(i, source, sign, draw):
        t, _ = records[i]
        prev = slope_word(sign*records[source][1], factor)
        adjustment = (dot(t, fractions)+prev*SPLIT+draw*(SCALE//TABLE))//SCALE
        z = dot(t, plan.whole)+adjustment
        packed = [montgomery(dot(t, row)+adjustment, q)
                  for row, q in zip(plan.rows, FIELDS, strict=True)]
        assert all((word*R-z) % q == 0 for word, q in zip(packed, FIELDS, strict=True))
        return z, packed

    checked = stale = wrap = 0
    for i, x in enumerate(inputs):
        draw = rng.randrange(TABLE)
        last, prior = quotient(i-1, i-2, 1, rng.randrange(TABLE))
        for sign in (-1, 1):
            z, current = quotient(i, i-1, sign, draw)
            error = a*(x*c+sign*inputs[i-1])*TABLE+(draw-z*TABLE)*c*c
            assert -widths*c*c < error < (TABLE+widths)*c*c
            digit = a*x+sign*last-c*z
            for j, q in enumerate(FIELDS):
                out = montgomery(records[i][0][j]*plan.raw[j]+sign*prior[j]+center(-c, q)*current[j], q)
                assert -q < out < q and (out*R**2-digit) % q == 0
            stale += quotient(i, i-2, sign, draw)[0] != z
            wrap += quotient(i, i-1, -sign, draw)[0] != z
            checked += 1
    assert stale and wrap
    print("Multiplier, seams, damaged scale, stale and sign changes", a, checked, damaged, stale, wrap)


def slim(source, row):
    old = 31680 if row else 32640
    new = 27456 if row else 28288
    source = _replace(source, "I hi[entries], lo[entries];", "I hi[entries];")
    source = _replace(source, f"sizeof(CarryStorage) == {old}", f"sizeof(CarryStorage) == {new}")
    source = _replace(source, "    a.lo[p] = x.lo;\n", "")
    source = _replace(source, "a.hi[lane-1],a.lo[lane-1]", "a.hi[lane-1]")
    return _replace(source, "a.hi[prior],a.lo[prior]", "a.hi[prior]")


def traffic(row):
    plain = wide = 0
    for tile in range(2):
        for warp in range(16):
            edge = 512+16*tile+warp
            body = list(range(32*warp, 32*warp+31))
            requests = offsets(warp, tile) if row else (body+[edge], [edge ^ 16]+body)
            for request in requests:
                plain += wavefronts(request, 1)
                wide += wavefronts(request, 2)
    repeats = (ROWS//16)*(TILES//2)
    print("Row layout, original and compact regular wavefronts", row,
          (11*plain+2*wide)*repeats, (11*plain+wide)*repeats)


def stage_compact(data, d, shift):
    """Give internal boundaries private weights. The slice exits through oct_carry."""
    plan, recovery = octet_plan(d, shift)
    data["gfn_short_plan.h"] = plan
    private = compact_source(data[CARRY]).replace("oct_carry", "short_carry")
    data["gfn_short_carry.cuh"] = _replace(private, "gfn_oct_plan.h", "gfn_short_plan.h")
    data[KERNEL] = data[KERNEL].replace("oct_carry", "short_carry")
    assert "oct_carry" not in data[KERNEL] and "short_carry::lift" in data[KERNEL]
    assert "if (i+1<count)" in data[SEGMENT] and "short_carry" not in data[SEGMENT]
    assert data[SEGMENT].count("oct_carry::launch<true>") == 1
    assert "multipliers[count-1]" in data[SEGMENT]
    return recovery


def compile_point(point, folder, rng):
    shift, d, _ = CASES[point]
    trial = configuration(point)
    data = trial.payload()
    recovery = stage_compact(data, d, shift)
    for a in (1, 3):
        seam_check((d << shift)**4, a, recovery, rng)
    for name, source in data.items():
        (folder/name).write_text(source)
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    (folder/"cooperative_groups.h").write_text(STUB)
    flags = [flag for flag in trial.build("g++-13", False) if flag.startswith("-D")]
    for row, base in ((False, 4325), (True, 4327)):
        kernel = revised(data[KERNEL]) if row else data[KERNEL]
        (folder/KERNEL).write_text(slim(kernel, row))
        seen = set()
        for name, _, ops in kernel_bodies(folder, UNIT, *flags):
            if not name.startswith("_ZN4ring8pipelineILi"):
                continue
            a = int(name.split("ILi")[1][0])
            seen.add(a)
            n = sum(ops.values())
            barriers = ops["bar.sync"], ops["bar.warp.sync"]
            shared = {k: v for k, v in ops.items() if ".shared." in k}
            print(point, row, a, n, "saving %", round(100*(1-n/base), 6), barriers, shared)
            assert 100*n <= 99*base
            assert barriers == ((5, 3) if row else (7, 1))
            assert ops["st.shared.b64"] == 3 and ops["ld.shared.b64"] == 2
            assert ops["st.shared.b32"] == 70 and ops["ld.shared.b32"] == 59
        assert seen == {1, 3}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    for row in (False, True):
        traffic(row)
    rng = Random(20261221636)
    with TemporaryDirectory() as tmp:
        for point in ("four", "one"):
            compile_point(point, Path(tmp), rng)
