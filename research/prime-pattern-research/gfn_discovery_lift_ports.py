"""Connected quarter-square replay with compact I/O and on-demand q restoration."""

from fractions import Fraction
from random import Random
from tempfile import TemporaryDirectory

import numpy as np

from gfn_discovery_lift_alarm import (
    alarm_roots, branch, emit, estimate, exact_lifts, fold, integer_library,
    missed_pattern, mont, roll, synthetic, transfer,
)
from gfn_discovery_lift_lazy import weighted
from gfn_discovery_lift_quarters import H, REFERENCE, TARGETS, coefficients, rows
from gfn_discovery_lift_radix import native, predict
from gfn_discovery_lift_recode import Predictor
from gfn_discovery_parity_check import GUARD, R, center
from gfn_discovery_quarter_mask import N, evaluate, first, second
from gfn_discovery_real_lift import T, real_square
from gfn_dither import square, value


SEED = 20261223104
CARRY_CAP = 10_800_829


def restore(plan, q, residues, auxiliary, normalized):
    """Recover each unscaled q input from five S words and a sixth observation."""
    t = plan.fixed[0]
    assert q != t and len(residues) == 5
    r_q = np.zeros(len(auxiliary), dtype=np.int64)
    r_t = np.zeros_like(r_q)
    ratio = np.zeros(len(auxiliary))
    for source, (p, *_) in zip(residues, plan.fields[:5], strict=True):
        part = plan.s//p
        u = center(source.astype(np.int64)*pow(part, -1, p) % p, p)
        r_q += u*center(part, q)
        r_t += u*center(part, t)
        ratio += u/p
    h = center(((auxiliary-r_t) % t)*pow(plan.s, -1, t) % t, t)
    assert np.max(np.abs(h)) <= plan.d+2
    approx = plan.d*normalized-ratio
    assert np.max(np.abs(h-approx)) < 3e-6
    assert np.array_equal(h, np.rint(approx))
    return (r_q+h*center(plan.s, q)) % q


def images(plan, digits):
    return [np.array([x % p for x in digits], dtype=np.int32) for p, *_ in plan.fields]


def stress(plan, j, rng):
    c, q = plan.radix, plan.fixed[j]
    digits = [0, plan.s, -plan.s, 1, -1, c, -c, c-1, 1-c]
    digits.extend(rng.randint(-c, c) for _ in range(4096))
    planes = images(plan, digits)
    assert all(row[0] == row[1] for row in planes[:5]) and planes[5+j][0] != planes[5+j][1]
    approx = np.array([x/c for x in digits])
    for sign in (-1, 1):
        got = restore(plan, q, planes[:5], planes[5], approx+sign*3.999e-9)
        assert np.array_equal(got, planes[5+j])
    bad = planes[5].copy()
    bad[0] = plan.s % plan.fixed[0]  # Change h by one without violating its magnitude limit.
    try:
        restore(plan, q, planes[:5], bad, approx)
    except AssertionError:
        return
    raise AssertionError("An inconsistent sixth word was accepted")


def project_sibling(sibling, width, t, q):
    """Finish the w/4 weighted sum after forming the opposite quarter."""
    m = width//4
    batch = min(m, 8)
    weights = np.array([center(pow(t, i, q), q) for i in range(m)], dtype=np.int64)
    assert np.max(np.abs(sibling)) < q and batch*(q-1)*(q//2) < 2**63
    groups = sibling.reshape(-1, batch, len(sibling)//m)
    partials = np.einsum("ij,ijk->ik", weights.reshape(-1, batch), groups)
    return (partials % q).sum(axis=0) % q


def emit_ports(plan, codec, a, corrected, carries, oracle):
    """Make two Montgomery reductions per quartet directly from the three carry terms."""
    j = codec.j
    q, _, _, scale = plan.fields[5+j]
    rho, f, _ = coefficients(q)
    width, t = next(alarm_roots(q, len(carries)))
    factors = (a*plan.cofactors[j], -plan.radix, 1)
    cap = codec.limits[6+j]+(q+sum(map(abs, f)))//2
    assert np.max(np.abs(corrected)) <= cap and np.max(np.abs(carries)) <= CARRY_CAP
    limits = (cap, CARRY_CAP, CARRY_CAP)
    terms = [v.reshape(4, -1) for v in (corrected, carries, roll(carries))]
    even = np.zeros(len(carries)//4, dtype=np.int64)
    odd = np.zeros_like(even)
    bound = 0
    for i in range(4):
        weights = [center(w*R*scale*pow(rho, i, q), q) for w in factors]
        bound += sum(limit*abs(w) for limit, w in zip(limits, weights, strict=True))
        acc = even if i % 2 == 0 else odd
        for column, w in zip(terms, weights, strict=True):
            acc += column[i]*w
    assert bound+H*q < 2**63
    peak = (bound+H*q)//R
    assert peak < H
    kept = mont(even+odd, q)
    sibling = mont(even-odd, q)
    assert max(np.max(np.abs(kept)), np.max(np.abs(sibling))) <= peak
    if peak >= q:
        kept = center(kept, q)
        sibling = center(sibling, q)
    assert np.array_equal(kept % q, fold(oracle, 4, rho, q)*scale % q)
    tiny = project_sibling(sibling, width, t, q)
    assert np.array_equal(tiny, fold(oracle, width, t, q)*scale % q)
    print("Emission bound, q, multiplier", peak, q, a)
    return kept.astype(np.int32), tiny.astype(np.int32)


def seed_ports(plan, j, source):
    q, _, _, scale = plan.fields[5+j]
    rho = coefficients(q)[0]
    width, t = next(alarm_roots(q, len(source)))
    return tuple((fold(source, w, root, q)*scale % q).astype(np.int32)
                 for w, root in ((4, rho), (width, t)))


def projected_square(module, packed, width, t, field, ratio):
    """Square a pre-folded scaled input, verifying its physical inverse normalization."""
    q, base, target, scale = field
    data = (packed.astype(np.int64) % q).astype(np.uint32)
    module.branch_square(data, len(data)*width, q, width, t)
    observed = data.astype(np.int64)
    raw = observed*pow(scale*scale, -1, q) % q
    gain = (N//8)*pow(R, -1, q)*ratio % q
    assert np.array_equal(observed*gain % q, raw*(target*pow(base, -1, q) % q) % q)
    return raw


def sparse_return(retained, slots, rho, q):
    raw = np.zeros(4*len(retained), dtype=np.int64)
    parts = raw.reshape(4, -1)
    parts[0] = retained*pow(slots, -1, q) % q
    if slots == 2:
        parts[1] = retained*pow(2*rho, -1, q) % q
    assert np.array_equal(fold(raw, 4, rho, q), retained)
    assert np.array_equal(fold(raw, 4, q-rho, q), retained if slots == 1 else np.zeros_like(retained))
    return raw


def other_fields(module, plan, j, image, bits):
    """Compute the ten intact columns. The input list has a hole at q."""
    n = len(bits)
    assert image[5+j] is None
    u = np.empty((5, n), dtype=np.int64)
    for i, (p, base, _, _) in enumerate(plan.fields[:5]):
        u[i] = center(branch(module, image[i], p)*pow(base, -1, p) % p, p)
    parity = np.bitwise_xor.reduce(u, axis=0) & 1
    parity[::2] ^= bits[:n//2] ^ bits[n//2:]
    v = np.empty((6, n), dtype=np.int64)
    for i, field in enumerate(plan.fields[5:]):
        if i == j:
            continue
        raw = branch(module, image[5+i], field[0])
        v[i], incoming = transfer(u, raw, field, plan.matrix[i], plan.radix,
                                  parity if i == 0 else None)
        if i == 0:
            tag = incoming
    return u, v, tag

def trial(module, plan, codec, state, panels, tables, y, draws, a, slots):
    """Choose the outgoing row using only compact observations and an alarm."""
    image, _, normalized = state
    kept, sibling = panels
    u, v, tag = tables
    j, n = codec.j, len(y)
    field = plan.fields[5+j]
    q = field[0]
    rho, f, g = coefficients(q)
    width, t = next(alarm_roots(q, n))
    gain = pow(2*plan.s*(T//q)*evaluate(f, -rho, q), -1, q)
    raw = sparse_return(kept, slots, rho, q)
    v[j], _ = transfer(u, raw, field, plan.matrix[j], plan.radix)
    provisional = v[j].copy()
    sample = estimate(codec, y, u, v, tag)
    lift = (rows(g, sample)+H) >> 32
    observed = sibling
    if slots == 1:
        correction = project_sibling(kept, width, t, q)
        assert np.array_equal(correction, fold(raw, width, t, q))
        observed = (observed-correction) % q
    else:
        assert not fold(raw, width, t, q).any()
    alarm = (fold(lift, width, t, q)-(roll(observed, t) % q)*gain) % q
    if slots == 1:
        wrong = (fold(lift, width, t, q)-(roll(sibling, t) % q)*gain) % q
        assert np.array_equal((alarm-wrong) % q, (roll(correction, t) % q)*gain % q)
    else:
        wrong = None
    if alarm.any():
        recovered = restore(plan, q, image[:5], image[5], normalized)
        replay = branch(module, recovered, q)
        v[j], _ = transfer(u, replay, field, plan.matrix[j], plan.radix)
    else:
        v[j] += rows(f, lift)
    output = emit(plan, j, v, tag, draws, a)
    compact = emit_ports(plan, codec, a, v[j], output[4], output[0][5+j])
    return output, compact, (provisional, sample, lift, alarm, wrong)


def compare(plan, j, tables, full, evidence, output, draws, a, slots):
    """Check the complete error projection and the emitted state against the full field."""
    _, v, tag = tables
    q = plan.fixed[j]
    _, f, g = coefficients(q)
    provisional, sample, lift, alarm, wrong = evidence
    if slots == 1:
        assert not np.array_equal(wrong, alarm)  # This fixture must expose the omitted term.
    expected, delta = exact_lifts(sample, provisional, full, q, g)
    errors = lift-expected
    assert np.array_equal(rows(f, lift)-delta, rows(f, errors))
    n = len(sample)
    width, t = next(alarm_roots(q, n))
    assert np.array_equal(alarm, fold(errors, width, t, q))
    if n == N:
        alias = np.zeros(n, dtype=np.int64)
        alias[::n//width] = missed_pattern(q, width, t)
        assert np.abs(alias).sum() == 5 and rows(f, alias).any()
        assert np.array_equal(alarm, fold(errors+alias, width, t, q))
    assert bool(alarm.any()) == bool(errors.any())
    assert np.all((v[j]-full) % q == 0)
    offset = (v[j]-full)//q
    v[j] = full
    reference = emit(plan, j, v, tag, draws, a)
    assert np.array_equal(output[3]+2*offset, reference[3])
    assert np.array_equal(output[4], reference[4])
    assert np.array_equal(output[1], reference[1])
    assert np.max(np.abs(output[2]-reference[2])) <= 1/H
    for actual, correct in zip(output[0], reference[0], strict=True):
        assert np.array_equal(actual, correct)
    print("n, d, q, a, slots, errors, active groups, offsets, verified words",
          n, plan.d, q, a, slots, np.count_nonzero(errors), np.count_nonzero(alarm),
          np.count_nonzero(offset), 11*n)
    return bool(alarm.any())


def exact_step(plan, digits, output, a):
    """Integer convolution and modular square independent of the transform."""
    c, n = plan.radix, len(digits)
    raw = square(digits)
    assert max(map(abs, raw)) < GUARD*plan.s*T
    r = [sum(center(x*pow(part, -1, field[0]), field[0])*part
             for part, field in zip(plan.parts, plan.fields[:5], strict=True)) for x in raw]
    quotient = [(x-y)//plan.s for x, y in zip(raw, r, strict=True)]
    carries = output[4].tolist()
    result = []
    for i in range(n):
        sign = -1 if i == 0 else 1
        d = plan.d*r[i]+sign*quotient[i-1]
        result.append(a*d-c*carries[i]+sign*carries[i-1])
    assert (plan.d*value(result, c)-a*(plan.d*value(digits, c))**2) % (c**n+1) == 0
    assert max(map(abs, result)) <= c
    assert np.array_equal(output[1], [x & 1 for x in result])
    assert max(abs(Fraction(x, c)-Fraction(y))
               for x, y in zip(result, output[2], strict=True)) < Fraction(4, 10**9)
    for got, want in zip(output[0], images(plan, result), strict=True):
        assert np.array_equal(got, want)
    return result


def connected(module, lib, make, q, physical):
    plan, j, ratio = weighted(make, q)
    codec = Predictor(plan, j, 1, False)
    field = plan.fields[5+j]
    rho = coefficients(q)[0]
    rng = Random(SEED)
    if physical:
        state = synthetic(plan, "wave")
    else:
        stress(plan, j, Random(SEED+1))
        c = plan.radix
        digits = [rng.randint(-c//2, c//2) for _ in range(128)]
        state = (images(plan, digits), np.array([x & 1 for x in digits]),
                 np.array([x/c for x in digits]))
    image, bits, normalized = state
    del state
    feedback = {1: normalized, 2: normalized}
    n = len(bits)
    ports = seed_ports(plan, j, image[5+j])
    for a in (1, 3):
        oracle = image[5+j]
        image[5+j] = None
        width, t = next(alarm_roots(q, n))
        panels = (projected_square(module, ports[0], 4, rho, field, ratio),
                  projected_square(module, ports[1], width, t, field, ratio))
        tables = other_fields(module, plan, j, image, bits)
        raw = branch(module, oracle, q)
        assert np.array_equal(panels[0], fold(raw, 4, rho, q))
        assert np.array_equal(panels[1], fold(raw, width, t, q))
        full, _ = transfer(tables[0], raw, field, plan.matrix[j], plan.radix)
        del raw
        draws = np.frombuffer(rng.randbytes(2*n), dtype="<u2").astype(np.int64)
        draws = (draws & 65528)+4
        for slots in (1, 2):
            normalized = feedback[slots]
            assert np.array_equal(restore(plan, q, image[:5], image[5], normalized), oracle)
            y = predict(lib, normalized, "scaled")
            ref = roll(real_square(lib, normalized))
            slack = REFERENCE+n*8.1e-9
            assert np.max(np.abs(ref))+slack < float(GUARD)*T/(plan.d*plan.radix)
            assert np.max(np.abs(y-ref))+slack < .1
            del ref
            output, compact, evidence = trial(module, plan, codec, (image, bits, normalized),
                                              panels, tables, y, draws, a, slots)
            triggered = compare(plan, j, tables, full, evidence, output, draws, a, slots)
            assert triggered == (physical and a == 1)
            if not physical:
                next_digits = exact_step(plan, digits, output, a)
            feedback[slots] = output[2]
            if slots == 1:
                first_ports = compact
                del output
            else:
                assert all(np.array_equal(x % q, z % q) for x, z in zip(first_ports, compact, strict=True))
            del evidence, y
        image, bits = output[:2]
        ports = compact
        if not physical:
            digits = next_digits
        del tables, full, output, panels


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    with TemporaryDirectory() as folder:
        module = integer_library(folder)
        lib = native(folder)
        for make in (first, second):
            for q, _ in TARGETS:
                connected(module, lib, make, q, False)
        connected(module, lib, second, TARGETS[1][0], True)
