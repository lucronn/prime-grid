"""Carry-coincident lift alarms at N=2^21, checked against the complete field."""

import ctypes as ct
from itertools import product
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np

import gfn_discovery_lift_wide_alarm as distances
from gfn_discovery_lift_alarm import (
    alarm_roots, branch, emit, estimate, exact_lifts, fold, integer_library, mont, roll,
    synthetic, transfer,
)
from gfn_discovery_lift_column import (
    CARRY_CAP, H, N, R, T, TARGETS, Predictor, bounds, center, coefficients, emission,
    encode, evaluate, first, layers, native, other_fields, polynomial, predict,
    projected_square, roots_for, rows, second, sparse_return, square_retained, undo, weighted,
)


W = 65536
SEED = 20261223741
HEADER = Path(__file__).with_suffix(".cuh")


def build(folder):
    path = folder/"temporal.so"
    run(["clang++", "-std=c++20", "-O3", "-Wall", "-Wextra", "-Werror", "-fPIC",
         "-shared", "-fsanitize=undefined", "-fsanitize-trap=undefined",
         "-I", str(HEADER.parent), "-x", "c++", "-", "-o", str(path)],
        input=f'#include "{HEADER.name}"\n', text=True, check=True, timeout=45)
    lib = ct.CDLL(str(path))
    word = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS,ALIGNED")
    wide = np.ctypeslib.ndpointer(dtype=np.int64, flags="C_CONTIGUOUS,ALIGNED")
    lib.time_carry_cpu.argtypes = [word, word, word, word, wide, ct.c_int]
    lib.time_front_cpu.argtypes = [word, word, wide, word, word, ct.c_int]
    lib.time_merge_cpu.argtypes = [wide, word, word, ct.c_int, ct.c_int]
    lib.time_finish_cpu.argtypes = [word, word, word, word, ct.c_int, ct.c_int]
    for method in (lib.time_carry_cpu, lib.time_front_cpu, lib.time_merge_cpu, lib.time_finish_cpu):
        method.restype = None
    return lib


def root_choices(q):
    old, base = next(alarm_roots(q, N))
    t = distances.wide_root(q, W, old, base)
    adjacent = distances.wide_root(q, W, old, base, 1)
    for second_root in (adjacent, pow(t, 129, q)):
        assert pow(second_root, W//4, q) == q-coefficients(q)[0]
        assert pow(second_root*pow(t, -1, q), 1024, q) == 1
        yield (t, second_root)


def limits(q):
    g = coefficients(q)[2]
    cap = (sum(map(abs, g))+1)//2
    b = 128*cap*(q//2)
    sibling = 8*layers(q, False)[2]*(q//2)
    assert q % (1 << 16) == 1 and max(b, sibling) < 2**63

    def reduced(x):
        assert x < 2**63
        result = (x+H*q)//R
        assert result < H
        return result

    after = reduced(b), reduced(sibling)
    # Adjust the high word only once on the second sibling sum.
    total = 8*after[1]*(q//2)
    assert total < 2**63 and (total+H*q)//R >= H
    high = q+(q-R//4)
    blocks = [reduced(8*after[0]*(q//2)), reduced(8*after[1]), high+(q+1)//2]
    assert max(blocks) < H and 256*max(blocks) < 2**63
    x = reduced(256*H)
    wrapped = reduced(x*(q//2))
    piece = reduced(16*x*max(x, wrapped))
    residual = reduced(2*piece*(q//2)+x)
    assert residual < q
    print("Final x, wrapped, half-product and discrepancy cap", x, wrapped, piece, residual)
    print("q, b cap, b and sibling partials, first and final bounds", q, cap,
          b, sibling, after, blocks)
    return cap


def powers(q, root, n):
    table = np.empty(n, dtype=np.int32)
    x = 1
    for i in range(n):
        table[i] = x-q if x > q//2 else x
        x = x*root % q
    return table


def merge(lib, q, partial, factors, sibling):
    """Both Montgomery reductions are undone only after the small exact sum."""
    count = 2048 if sibling else 512
    assert partial.size == count*32*(1 if sibling else 2)
    weights = np.ascontiguousarray(factors, dtype=np.int32)
    assert weights.shape == (count, 2) and weights.ctypes.data % 8 == 0
    out = np.empty((2, count//8, 32), dtype=np.int32)
    lib.time_merge_cpu(partial, weights, out, q, int(sibling))
    small = out.sum(axis=1, dtype=np.int64) % q
    return small*(R*R % q) % q, out


def folding_check(array, q, roots):
    return np.stack([fold(array, W, t, q) for t in roots])


def carry(lib, plan, j, a, lift, corrected, h, roots):
    """Use the last diagonal update to supply b to all 128 successive tiles."""
    q, _, _, scale = plan.fields[5+j]
    rho, f, g = coefficients(q)
    assert np.max(np.abs(lift)) <= (sum(map(abs, g))+1)//2
    assert np.max(np.abs(h)) <= CARRY_CAP
    assert np.max(np.abs(corrected)) <= bounds(plan)[6+j]+(q+sum(map(abs, f)))//2
    rows_in = np.stack([encode(x) for x in
                        (corrected-f[0]*lift, lift, h, roll(h))], axis=-1)
    factors = []
    for i in range(4):
        ratio = R*scale*pow(rho, i, q)
        terms = [center(x*ratio, q) for x in (a*plan.cofactors[j], -plan.radix, 1)]
        factors.append([*terms, f[0]])
    factors = np.array(factors, dtype=np.int32)
    epochs = np.stack([powers(q, t, 128) for t in roots], axis=1)
    assert rows_in.ctypes.data % 16 == factors.ctypes.data % 16 == epochs.ctypes.data % 8 == 0
    words = np.empty((128, 512, 32), dtype=np.int32)
    partial = np.empty((2, 512, 32), dtype=np.int64)
    lib.time_carry_cpu(rows_in, factors, epochs, words, partial, q)
    saved = words.transpose(1, 0, 2).reshape(-1)
    assert np.array_equal(saved, emission(plan, j, a, corrected, h, True))
    del rows_in
    weights = np.stack([powers(q, pow(t, 128, q), 512) for t in roots], axis=1)
    actual, blocks = merge(lib, q, partial, weights, False)
    assert np.array_equal(actual, folding_check(lift, q, roots))
    return saved, actual, blocks


def front(lib, saved, plan, j, roots, packet_roots, leaves):
    q, _, _, scale = plan.fields[5+j]
    data = np.empty((64, 16, 8, 64), dtype=np.int32)
    partial = np.empty((64, 2, 8, 64), dtype=np.int64)
    weights = powers(q, roots[0], W//4)
    lib.time_front_cpu(encode(saved), data, partial, weights, packet_roots, q)
    panels = data.transpose(1, 2, 0, 3).reshape(16, -1).astype(np.int64)
    assert np.max(np.abs(panels)) <= layers(q, False)[6]
    source = undo(saved, plan, j, True)
    kept = fold(source, 4, coefficients(q)[0], q)*scale % q
    assert np.array_equal(panels % q, evaluate(kept, leaves, q))

    # One contiguous group of 32 columns shares the exponent ratio at all eight terms.
    phase = roots[1]*pow(roots[0], -1, q) % q
    assert pow(phase, 1024, q) == 1
    phase_table = powers(q, phase, 1024)
    pair, half, row, side = np.indices((64, 2, 8, 2))
    first_index = row*128+2*pair+side
    assert (first_index+half*8192+7*1024).max() == W//4-1
    factors = np.stack([np.ones(2048, dtype=np.int32), phase_table[first_index.ravel()]], axis=1)
    sums, blocks = merge(lib, q, partial, factors, True)
    expected = folding_check(source, q, roots)*scale % q
    assert np.array_equal(sums, expected)
    factors[:, 1] = 1
    wrong, _ = merge(lib, q, partial, factors, True)
    assert np.array_equal(wrong[1], sums[0]) and not np.array_equal(wrong[1], sums[1])
    return panels % q, sums, blocks


def squares(lib, integer, saved, plan, j, ratio, roots, packet_roots, leaves):
    field = plan.fields[5+j]
    q = field[0]
    assert (N//(8*W))*pow(R, -1, q)*(W*ratio) % q == (N//8)*pow(R, -1, q)*ratio % q
    retained, siblings, blocks = front(lib, saved, plan, j, roots, packet_roots, leaves)
    kept = square_retained(integer, field, ratio, retained, leaves)
    images = [projected_square(integer, y, W, t, field, ratio)
              for t, y in zip(roots, siblings, strict=True)]
    # Direct 32-coefficient twisted convolution provides an independent check.
    for values, t, got in zip(siblings, roots, images, strict=True):
        trial = np.zeros(32, dtype=np.int64)
        for k, x in enumerate(values):
            shifted = np.roll(values, k)
            shifted[:k] = shifted[:k]*t % q
            trial = (trial+shifted*x) % q
        assert np.array_equal(trial*pow(field[3]**2, -1, q) % q, got)
    return kept, np.stack(images), blocks


def warp_finish(s_blocks, b_blocks, q, factors, constant):
    """Independently replay the two warp trees on every actual block."""
    lanes = np.arange(32)

    def fold_warp(x, distances):
        for d in distances:
            moved = x[..., lanes ^ d]
            high = (moved >> 32).astype(np.int32)
            low = moved.astype(np.uint32)
            x = x+high.astype(np.int64)*R+low
        return x

    def normalize(data):
        # Lane l reads rows l, l+32, ... from the same output coordinate.
        x = data.reshape(2, -1, 32, 32).sum(axis=1).transpose(0, 2, 1)
        total = fold_warp(x, (1, 2, 4, 8, 16))
        assert np.all(total == data.sum(axis=1)[:, :, None])
        return mont(total[:, :, 0], q)

    here = normalize(s_blocks)
    wrapped = mont(here*factors.astype(np.int64)[:, None], q)
    lift = normalize(b_blocks)
    other = (lanes[:, None]-lanes-1) % 32
    reverse = np.where(lanes < lanes[:, None], here[:, other], wrapped[:, other])
    pieces = fold_warp(here[:, None, :]*reverse, (1, 2, 4, 8))
    part = mont(pieces, q)
    result = mont((part+part[:, :, lanes ^ 16])*constant-lift[:, :, None], q)
    assert np.all(result == result[:, :, :1])
    vote = result[0, :, 0] | result[1, :, 0]
    for d in (1, 2, 4, 8, 16):
        vote = vote | vote[lanes ^ d]
    assert np.all((vote != 0) == result.any())
    return result[:, :, 0]


def finish(lib, plan, j, roots, b_blocks, s_blocks, projected, squares_full):
    """Compare the actual merged words with direct projections of the full length arrays."""
    q, _, _, scale = plan.fields[5+j]
    rho, f, _ = coefficients(q)
    gain = pow(2*plan.s*(T//q)*polynomial(f, -rho, q), -1, q)
    factor = center(R**4*gain*pow(scale, -2, q), q)
    wrapped = np.array([center(t*R, q) for t in roots], dtype=np.int32)
    result = np.empty((2, 32), dtype=np.int32)
    lib.time_finish_cpu(s_blocks, b_blocks, result, wrapped, factor, q)
    assert np.array_equal(result, warp_finish(s_blocks, b_blocks, q, wrapped, factor))
    canonical = (result.astype(np.int64)*center(-R**4, q)) % q
    shifts = np.stack([roll(x, t) % q for x, t in zip(squares_full, roots, strict=True)])
    assert np.array_equal(canonical, (projected-shifts*gain) % q)
    assert np.array_equal(result != 0, canonical != 0)
    return canonical


def merge_stress(lib, q):
    """Construct bounded partials requiring the adjusted high word."""
    cap = 8*layers(q, False)[2]*(q//2)
    z = ((cap-H)//R)*R+H
    value = (z >> 32)+(q+1)//2
    for weight in range(q//2, q//2-4096, -1):
        total = 8*value*weight
        assert total < 2**63
        unadjusted = (total-center((total*(2-q)) % R, R)*q)//R
        if unadjusted >= H:
            break
    else:
        raise AssertionError("Missing overflow control")
    factors = np.full((2048, 2), weight, dtype=np.int32)
    partials = np.full((2048, 32), z, dtype=np.int64)
    got, _ = merge(lib, q, partials, factors, True)
    assert np.all(got[0] == (2048*z) % q)
    assert np.all(got[1] == (2048*z*weight) % q)
    print("Unadjusted overflow control, z, weight, result", z, weight, unadjusted)


def fixtures(lib, integer):
    rng = np.random.default_rng(SEED)
    for q, _ in TARGETS:
        cap = limits(q)
        merge_stress(lib, q)
        packet_roots, leaves = roots_for(q)
        for make in (first, second):
            plan, j, ratio = weighted(make, q)
            max_v = bounds(plan)[6+j]+(q+sum(map(abs, coefficients(q)[1])))//2
            lift = rng.integers(-cap, cap+1, N, dtype=np.int64)
            v = rng.integers(-max_v, max_v+1, N, dtype=np.int64)
            h = rng.integers(-CARRY_CAP, CARRY_CAP+1, N, dtype=np.int64)
            for column, limit in ((lift, cap), (v, max_v), (h, CARRY_CAP)):
                column.reshape(-1, 32)[:, :2] = [-limit, limit]
            for a, roots in product((1, 3), root_choices(q)):
                saved, observed, b_blocks = carry(lib, plan, j, a, lift, v, h, roots)
                retained, siblings, s_blocks = squares(lib, integer, saved, plan, j, ratio, roots,
                                                       packet_roots, leaves)
                finish(lib, plan, j, roots, b_blocks, s_blocks, observed, siblings)
                raw = undo(saved, plan, j, True)
                full = branch(integer, raw, q)
                assert np.array_equal(retained, fold(full, 4, coefficients(q)[0], q))
                assert np.array_equal(siblings, folding_check(full, q, roots))
                print("Checked d, q, a, roots, nonzero projection words", plan.d, q, a,
                      roots, np.count_nonzero(observed))

        t, companion = list(root_choices(q))[1]
        errors = np.zeros(N, dtype=np.int64)
        weights = []
        for c, exponents in enumerate((distances.alias(q, W, t), distances.inherited(q, W, t),
                                       distances.pair(q, W, t))):
            for pos, weight in distances.coefficients(exponents, W).items():
                errors[32*pos+c] = weight
            weights.append(len(exponents))
        _, result, _ = carry(lib, plan, j, a, errors, v, h, (t, companion))
        assert not result[0].any() and np.flatnonzero(result[1]).tolist() == [0, 1]
        print("Single, old and pair miss weights, second residues", weights, result[1, :3])


def connected(lib, integer, real):
    q = TARGETS[1][0]
    plan, j, ratio = weighted(second, q)
    field = plan.fields[5+j]
    rho, f, g = coefficients(q)
    codec = Predictor(plan, j, 1, False)
    roots = list(root_choices(q))[1]
    packet_roots, leaves = roots_for(q)
    image, bits, normalized = synthetic(plan, "wave")
    saved = image[5+j].astype(np.int64).reshape(4, -1)
    for i, row in enumerate(saved):
        factor = field[3]*pow(rho, i, q) % q
        row[:] = center(row*factor % q, q)
    saved = saved.ravel().astype(np.int32)
    rng = Random(SEED)
    for a in (1, 3):
        oracle = image[5+j]
        image[5+j] = None
        saved.flags.writeable = False
        kept, check, s_blocks = squares(lib, integer, saved, plan, j, ratio, roots, packet_roots, leaves)
        u, v, tag = other_fields(integer, plan, j, image, bits)
        raw = sparse_return(kept, 2, rho, q)
        assert not folding_check(raw, q, roots).any()
        provisional, _ = transfer(u, raw, field, plan.matrix[j], plan.radix)
        v[j] = provisional
        sample = estimate(codec, predict(real, normalized, "scaled"), u, v, tag)
        lift = (rows(g, sample)+H) >> 32
        v[j] += rows(f, lift)
        draws = np.frombuffer(rng.randbytes(2*N), dtype="<u2").astype(np.int64)
        draws = (draws & 65528)+4

        # Publish a tentative result to separate storage before the alarm is known.
        outgoing = emit(plan, j, v, tag, draws, a)
        trial, projected, b_blocks = carry(lib, plan, j, a, lift, v[j], outgoing[4], roots)
        assert np.array_equal(undo(trial, plan, j, True), outgoing[0][5+j])
        alarm = finish(lib, plan, j, roots, b_blocks, s_blocks, projected, check)
        trigger = alarm.any()
        if trigger:
            del outgoing
            replay = branch(integer, undo(saved, plan, j, True), q)
            v[j], _ = transfer(u, replay, field, plan.matrix[j], plan.radix)
            outgoing = emit(plan, j, v, tag, draws, a)
            accepted = emission(plan, j, a, v[j], outgoing[4], True)
            assert not np.array_equal(accepted, trial)
            del replay
        else:
            accepted = trial

        reference = branch(integer, oracle, q)
        assert np.array_equal(kept, fold(reference, 4, rho, q))
        assert np.array_equal(check, folding_check(reference, q, roots))
        full, _ = transfer(u, reference, field, plan.matrix[j], plan.radix)
        exact, _ = exact_lifts(sample, provisional, full, q, g)
        error = lift-exact
        assert np.array_equal(alarm, folding_check(error, q, roots))
        assert trigger == error.any() == (a == 1)
        offset, remainder = np.divmod(v[j]-full, q)
        assert not remainder.any()
        v[j] = full
        expected = emit(plan, j, v, tag, draws, a)
        for x, y in zip(outgoing[0], expected[0], strict=True):
            assert np.array_equal(x, y)
        assert np.array_equal(outgoing[1], expected[1])
        assert np.max(np.abs(outgoing[2]-expected[2])) <= 1/H
        assert np.array_equal(outgoing[3]+2*offset, expected[3])
        assert np.array_equal(outgoing[4], expected[4])
        assert np.array_equal(undo(accepted, plan, j, True), expected[0][5+j])
        print("Multiplier, errors, alarm counts, offsets, words", a, np.count_nonzero(error),
              np.count_nonzero(alarm, axis=1), np.count_nonzero(offset), 11*N)
        image, bits, normalized = outgoing[:3]
        saved = accepted
        del expected, outgoing, u, v, tag, sample, provisional, error, exact, full, reference


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        module = build(folder)
        reference_module = integer_library(folder)
        fixtures(module, reference_module)
        connected(module, reference_module, native(folder))
