"""Physical q forward and alarm using the original signed carry rows."""

import ctypes as ct
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np
from flint import fmpz

from gfn_discovery_lift_alarm import (
    alarm_roots, branch, emit, estimate, fold, integer_library, mont, roll, synthetic, transfer,
)
from gfn_discovery_lift_lazy import weighted
from gfn_discovery_lift_ports import (
    CARRY_CAP, compare, other_fields, projected_square, seed_ports, sparse_return,
)
from gfn_discovery_lift_quarters import H, TARGETS, coefficients, rows
from gfn_discovery_lift_radix import native, predict
from gfn_discovery_lift_recode import Predictor, bounds
from gfn_discovery_parity_check import R, center, nearest
from gfn_discovery_quarter_mask import N, evaluate as polynomial, first, second
from gfn_discovery_real_lift import T
from gfn_dither_columns_ptx import RUNTIME, kernel_bodies
from gfn_skip_layers import layers


SEED = 20261223125
HEADER = Path(__file__).with_suffix(".cuh")


def compile_packet(folder):
    target = folder/"q_column.so"
    run(["clang++", "-std=c++20", "-O3", "-shared", "-fPIC", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fsanitize-trap=undefined", "-x", "c++", "-",
         "-I", str(HEADER.parent), "-o", str(target)], input=f'#include "{HEADER.name}"\n',
        text=True, check=True, timeout=30)
    module = ct.CDLL(str(target))
    vector = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
    partial = np.ctypeslib.ndpointer(dtype=np.int64, flags="C_CONTIGUOUS")
    module.q_front_cpu.argtypes = [vector, vector, partial, vector, vector]+[ct.c_int]*3
    module.q_front_cpu.restype = None
    return module


def virtual(folder):
    (folder/"cuda_runtime.h").write_text(RUNTIME)
    source = f'#include "{HEADER.name}"\n'
    for mode in (0, 1, 2):
        source += f"""template __global__ void q_front<{mode}>(const int32_t* __restrict__,
            int32_t* __restrict__, int64_t* __restrict__, const int32_t* __restrict__,
            const q_column::Root* __restrict__, int32_t, int);\n"""
    totals = {}
    for name, body, ops in kernel_bodies(folder, source):
        mode = int(name.split("Li")[1][0])
        assert not any(op.startswith(("bra", "shfl", "bar.")) for op in ops)
        totals[mode] = sum(ops.values())
        print("Mode, virtual sites, global traffic sites", mode, totals[mode],
              {k: v for k, v in sorted(ops.items()) if ".global" in k})
    assert set(totals) == {0, 1, 2}
    print("Forward increments", totals[1]-totals[0], totals[2]-totals[0])


def roots_for(q):
    """Return the two split weights, the 15 subtree roots, and its 16 leaf values."""
    rho = coefficients(q)[0]
    roots = [pow(rho, 2, q), rho]
    leaves = [rho]
    for _ in range(4):
        branch_roots = [int(fmpz(t).sqrtmod(q)) for t in leaves]
        assert [w*w % q for w in branch_roots] == leaves
        roots.extend(branch_roots)
        leaves = [u for w in branch_roots for u in (w, q-w)]
    assert len(set(leaves)) == 16 and all(pow(w, 16, q) == rho for w in leaves)
    values = [center(w, q) for w in roots]
    encoded = np.array([(v, nearest(R*v, q)) for v in values], dtype=np.int32)
    return encoded, leaves


def check_bounds(q):
    path = layers(q, False)
    limit = 0
    for make in (first, second):
        plan, j, _ = weighted(make, q)
        cap = bounds(plan)[6+j]+(q+sum(map(abs, coefficients(q)[1])))//2
        for a in (1, 3):
            for i in range(4):
                scale = plan.fields[5+j][3]*pow(coefficients(q)[0], i, q)
                w = [abs(center(R*scale*x, q))
                     for x in (a*plan.cofactors[j], -plan.radix, 1)]
                numerator = cap*w[0]+CARRY_CAP*(w[1]+w[2])
                assert numerator+H*q < 2**63
                limit = max(limit, (numerator+H*q)//R)
    assert 2*limit < H and limit < q
    assert 4*(q//2) >= H  # Even four individually centered inputs can overflow.
    pad = q-R//4
    assert q+2*pad <= path[2] and max(path) < H
    width, _ = next(alarm_roots(q, N))
    group = 8*path[2]*(q//2)
    total = width//32*(R-1+abs(center(R, q))*((group+R-1)//R))
    assert max(group, total) < 2**63
    print("q, emitted cap, natural pair, first merge, four layers, partial and merge",
          q, limit, path[1], path[2], path[6], group, total)
    return limit


def encode(values):
    """Tile-major positions, 32 adjacent columns stored together per row."""
    return np.ascontiguousarray(values.reshape(-1, 128, 32).transpose(1, 0, 2), dtype=np.int32)


def apply(module, q, mode, source, roots):
    width, t = next(alarm_roots(q, N))
    assert len(source) == (N//4 if mode == 0 else N)
    weights = np.array([center(pow(t, i, q), q) for i in range(width//4)], dtype=np.int32)
    data = np.empty((64, 16, 8, 64), dtype=np.int32)
    sums = np.zeros((64, 2, 8, 64), dtype=np.int64)
    module.q_front_cpu(encode(source), data, sums, weights, roots, q, width, mode)
    # The inner block is a 16-way split of each 8-by-4096 slice.
    out = data.transpose(1, 2, 0, 3).reshape(16, -1).astype(np.int64)
    assert np.max(np.abs(out)) <= layers(q, False)[6]
    if mode == 0:
        assert not sums.any()
        return out % q, None
    assert np.max(np.abs(sums)) <= 8*layers(q, False)[2]*(q//2)
    merged = (sums & (R-1))+(sums >> 32)*center(R, q)
    # Equal columns modulo L receive both 8-term partials of every contributing lane.
    compact = merged.transpose(1, 2, 0, 3).reshape(width//32, N//width)
    return out % q, compact.sum(axis=0) % q


def evaluate(kept, leaves, q):
    # Direct polynomial evaluation, independent of the binary split order.
    digits = kept.reshape(16, -1).astype(np.int64)
    values = np.zeros_like(digits)
    for dst, point in zip(values, leaves, strict=True):
        for coefficient in reversed(digits):
            dst[:] = (dst*point+coefficient) % q
    return values


def square_panels(module, plan, j, ratio, panels, leaves):
    """Square the actual 16 sections and recombine their retained parent with interpolation."""
    field = plan.fields[5+j]
    q = field[0]
    width, t = next(alarm_roots(q, N))
    values, sibling = panels
    # If an inverse of length N/m uses its own (N/m)/8 gain, multiply
    # its terminal weight by m before comparing to the old N/8 normalization.
    original = (N//8)*pow(R, -1, q)*ratio % q
    for m in (4, 64, width):
        corrected = (N//(8*m))*pow(R, -1, q)*(m*ratio) % q
        assert corrected == original
    result = square_retained(module, field, ratio, values, leaves)
    return result, projected_square(module, sibling, width, t, field, ratio)


def square_retained(module, field, ratio, values, leaves):
    """Square and interpolate the 16 retained sections."""
    q = field[0]
    result = np.zeros((16, N//64), dtype=np.int64)
    for source, point in zip(values, leaves, strict=True):
        child = projected_square(module, source, 64, point, field, ratio)
        for i, dst in enumerate(result):
            weight = pow(16*pow(point, i, q), -1, q)
            dst[:] = (dst+weight*child) % q
    return result.reshape(-1)


def emission(plan, j, a, v, h, weighted_input):
    q, _, _, scale = plan.fields[5+j]
    rho = coefficients(q)[0]
    words = np.empty((4, N//4), dtype=np.int32)
    terms = [x.reshape(4, -1) for x in (v, h, roll(h))]
    for i in range(4):
        factor = scale*(pow(rho, i, q) if weighted_input else 1)
        weights = [center(w*R*factor, q) for w in (a*plan.cofactors[j], -plan.radix, 1)]
        dot = sum(x[i]*w for x, w in zip(terms, weights, strict=True))
        result = mont(dot, q)
        assert np.max(np.abs(result)) < q
        words[i] = result
    return words.ravel()


def undo(source, plan, j, weighted_input):
    q, _, _, scale = plan.fields[5+j]
    rho = coefficients(q)[0]
    recovered = source.astype(np.int64).reshape(4, -1)
    for i, row in enumerate(recovered):
        factor = scale*(pow(rho, i, q) if weighted_input else 1)
        row[:] = row*pow(factor, -1, q) % q
    return recovered.ravel()


def checked_outputs(module, plan, j, inputs, raw, roots, leaves):
    q = plan.fixed[j]
    kept, sibling = seed_ports(plan, j, raw)
    exact = evaluate(kept, leaves, q)
    control, _ = apply(module, q, 0, kept, roots)
    assert np.array_equal(exact, control)
    for mode, source in enumerate(inputs, 1):
        assert np.array_equal(undo(source, plan, j, mode == 2), raw)
        panels = apply(module, q, mode, source, roots)
        assert np.array_equal(panels[0], exact) and np.array_equal(panels[1], sibling)
    return panels


def fixtures(module, integer):
    rng = np.random.default_rng(SEED)
    for q, _ in TARGETS:
        rho = coefficients(q)[0]
        width, t = next(alarm_roots(q, N))
        roots, leaves = roots_for(q)
        limit = check_bounds(q)
        for make in (first, second):
            plan, j, ratio = weighted(make, q)
            cap = bounds(plan)[6+j]+(q+sum(map(abs, coefficients(q)[1])))//2
            v = rng.integers(-cap, cap+1, N, dtype=np.int64)
            h = rng.integers(-CARRY_CAP, CARRY_CAP+1, N, dtype=np.int64)
            v[:3] = [-cap, 0, cap]
            h[:3] = [CARRY_CAP, 0, -CARRY_CAP]
            for a in (1, 3):
                raw = (v*center(a*plan.cofactors[j], q)-h*center(plan.radix, q)+roll(h)) % q
                inputs = [emission(plan, j, a, v, h, pre) for pre in (False, True)]
                assert all(np.max(np.abs(x)) <= limit for x in inputs)
                panels = checked_outputs(module, plan, j, inputs, raw, roots, leaves)
                retained, alarm = square_panels(integer, plan, j, ratio, panels, leaves)
                full = branch(integer, raw, q)
                assert np.array_equal(retained, fold(full, 4, rho, q))
                assert np.array_equal(alarm, fold(full, width, t, q))
                print("Physical checks d, q, scalar, retained and alarm words", plan.d, q, a,
                      len(retained), len(alarm))
        # Force a bad first root on a dense signed stress image.
        stress = rng.integers(-q, q+1, N, dtype=np.int32)
        stress.reshape(4, -1)[:, :2] = [-q, q]
        exact = evaluate(fold(stress, 4, rho, q), leaves, q)
        good, sibling = apply(module, q, 1, stress, roots)
        assert np.array_equal(exact, good) and np.array_equal(sibling, fold(stress, width, t, q))
        broken = roots.copy()
        broken[0] *= -1
        bad, _ = apply(module, q, 1, stress, broken)
        assert not np.array_equal(exact, bad)
        print("Rejected wrong root, q and changed words", q, np.count_nonzero(exact != bad))
        # All sixteen sign combinations of maximal preweighted representatives.
        pre = np.zeros((4, N//4), dtype=np.int32)
        for i in range(4):
            pre[i, :16] = np.where(np.arange(16) & (1 << i), limit, -limit)
        assert pre.sum(axis=0).max() > H
        unweighted = undo(pre.ravel(), plan, j, True)
        kept, sibling = seed_ports(plan, j, unweighted)
        result, observed = apply(module, q, 2, pre.ravel(), roots)
        assert np.array_equal(result, evaluate(kept, leaves, q))
        assert np.array_equal(sibling, observed)


def overflow_control():
    """Four bounded Montgomery emissions can overflow a direct signed sum."""
    q = TARGETS[0][0]
    plan, j, _ = weighted(first, q)
    cap = bounds(plan)[6+j]+(q+sum(map(abs, coefficients(q)[1])))//2
    v = np.array([1026820329, -1142442993, 872757352, -987593718], dtype=np.int64)
    assert max(abs(v)) <= cap
    rho = coefficients(q)[0]
    base = R*plan.fields[5+j][3]*plan.cofactors[j]
    factors = np.array([center(base*pow(rho, i, q), q) for i in range(4)], dtype=np.int64)
    words = mont(v*factors, q)
    assert words.sum() == 2445768706 and words.sum() > H
    assert abs(words[::2].sum()) < H and abs(words[1::2].sum()) < H
    print("Unsafe direct sum", words.tolist(), words.sum())


def connected(module, integer, lib):
    """Use the actual compact panels to choose between correction and full replay."""
    q = TARGETS[1][0]
    plan, j, ratio = weighted(second, q)
    field = plan.fields[5+j]
    scale = field[3]
    codec = Predictor(plan, j, 1, False)
    rho, f, g = coefficients(q)
    width, t = next(alarm_roots(q, N))
    gain = pow(2*plan.s*(T//q)*polynomial(f, -rho, q), -1, q)
    roots, leaves = roots_for(q)
    rng = Random(SEED)
    image, bits, normalized = synthetic(plan, "wave")
    raw = image[5+j].astype(np.int64)
    ordinary = center(raw*scale % q, q).astype(np.int32)
    saved = ordinary.copy().reshape(4, -1)
    for i, row in enumerate(saved):
        row[:] = center(row.astype(np.int64)*pow(rho, i, q) % q, q)
    saved = saved.ravel()
    del raw
    for a in (1, 3):
        oracle = image[5+j]
        image[5+j] = None
        saved.flags.writeable = False
        panels = checked_outputs(module, plan, j, (ordinary, saved), oracle, roots, leaves)
        kept, alarm_image = square_panels(integer, plan, j, ratio, panels, leaves)
        del panels
        tables = other_fields(integer, plan, j, image, bits)
        u, v, tag = tables
        raw = sparse_return(kept, 2, rho, q)
        assert not fold(raw, width, t, q).any()
        v[j], _ = transfer(u, raw, field, plan.matrix[j], plan.radix)
        provisional = v[j].copy()
        sample = estimate(codec, predict(lib, normalized, "scaled"), u, v, tag)
        lift = (rows(g, sample)+H) >> 32
        alarm = (fold(lift, width, t, q)-(roll(alarm_image, t) % q)*gain) % q
        draws = np.frombuffer(rng.randbytes(2*N), dtype="<u2").astype(np.int64)
        draws = (draws & 65528)+4
        if alarm.any():
            replay = branch(integer, undo(saved, plan, j, True), q)
            v[j], _ = transfer(u, replay, field, plan.matrix[j], plan.radix)
            del replay
        else:
            v[j] += rows(f, lift)
        output = emit(plan, j, v, tag, draws, a)
        ordinary, saved = (emission(plan, j, a, v[j], output[4], pre) for pre in (False, True))
        assert np.array_equal(undo(saved, plan, j, True), output[0][5+j])
        reference = branch(integer, oracle, q)
        assert np.array_equal(kept, fold(reference, 4, rho, q))
        assert np.array_equal(alarm_image, fold(reference, width, t, q))
        full, _ = transfer(u, reference, field, plan.matrix[j], plan.radix)
        evidence = provisional, sample, lift, alarm, None
        triggered = compare(plan, j, tables, full, evidence, output, draws, a, 2)
        assert triggered == (a == 1)
        image, bits, normalized = output[:3]
        del tables, u, v, tag, full, reference, evidence, provisional, sample, lift, output, raw


def layout():
    """Audit the physical addresses of all three packet streams and weight broadcasts."""
    lane = np.arange(512, dtype=np.int32)
    col, row = lane % 64, lane//64
    register = np.arange(16, dtype=np.int32)[:, None]
    quarters = 4096*np.arange(4, dtype=np.int32)[:, None, None]
    read = np.zeros(N, dtype=bool)
    write = np.zeros(N//4, dtype=bool)
    partial = np.zeros(N//32, dtype=bool)
    for pair in range(64):
        start = (2*pair+col//32)*16384+32*row+col%32
        addresses = start+256*register+quarters
        logical = (row+8*register)*4096+64*pair+col+quarters*128
        assert np.array_equal(addresses, logical//32%128*16384+logical//4096*32+logical%32)
        outputs = (pair*16+register)*512+lane
        sums = pair*1024+512*np.arange(2)[:, None]+lane
        for seen, data in ((read, addresses), (write, outputs), (partial, sums)):
            assert np.all(data[..., ::32]%32 == 0)
            assert np.all(np.diff(data.reshape(-1, 32), axis=1) == 1)
            seen[data] = True
        for q, _ in TARGETS:
            width, _ = next(alarm_roots(q, N))
            stride = width//512
            lookup = (row+8*register)*stride+pair//(64//stride)
            assert np.array_equal(lookup, logical[0]//(N//width))
            assert np.all(np.diff(lookup.reshape(-1, 32), axis=1) == 0)
    assert read.all() and write.all() and partial.all()
    # For a 4-by-8 carry warp, select one aligned 16-byte record per quarter.
    offsets = np.arange(32)//8*16
    assert len(set(offsets//32)) == 2
    print("Read, retained, partial words, weight and carry-vector sectors",
          len(read), len(write), len(partial), N//128, 2*N//32)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    layout()
    overflow_control()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        module = compile_packet(folder)
        integer = integer_library(folder)
        virtual(folder)
        fixtures(module, integer)
        connected(module, integer, native(folder))
