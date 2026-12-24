"""Test whole-step alarms on full-size prime-search carry feedback."""

import ctypes as ct
from fractions import Fraction as F
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np

from gfn_discovery_lift_blocks import SPAN, head
from gfn_discovery_lift_folded import sibling_root
from gfn_discovery_lift_lazy import weighted
from gfn_discovery_lift_quarters import (
    H, REFERENCE, TARGETS, bucket_max, coefficients, power_prefix, rows,
)
from gfn_discovery_lift_radix import SCALE, native, predict
from gfn_discovery_lift_recode import Predictor
from gfn_discovery_lift_syndrome import root
from gfn_discovery_parity_check import GUARD, R, center, nearest
from gfn_discovery_quarter_mask import N, evaluate, first, second
from gfn_discovery_real_lift import T, real_square
from gfn_dither import square, value

SEED = 20261223061
SUBGROUPS = {TARGETS[0][0]: (1024, 128), TARGETS[1][0]: (2048, 64)}
LIMITS = (20, 24, 28, 30, 31)  # denominator 32


def integer_library(folder):
    target = Path(folder)/"branch.so"
    run(["clang++", "-std=c++20", "-O3", "-Wall", "-Wextra", "-Werror", "-shared", "-fPIC",
         "-fsanitize=undefined", "-fsanitize-trap=undefined",
         str(Path(__file__).with_suffix(".cpp")), "-o", str(target)], check=True)
    module = ct.CDLL(str(target))
    vector = np.ctypeslib.ndpointer(dtype=np.uint32, ndim=1, flags="C_CONTIGUOUS")
    module.branch_square.argtypes = [vector]+[ct.c_uint32]*4
    module.branch_square.restype = None
    return module


def roll(x, t=-1):
    result = np.roll(x, 1)
    result[0] *= t
    return result


def fold(source, width, t, q):
    """Centered eight-product partials keep signed sums within 64 bits."""
    assert pow(t, width, q) == q-1 and len(source) % width == 0
    assert np.max(np.abs(source)) <= q
    weights = np.array([center(pow(t, i, q), q) for i in range(width)], dtype=np.int64)
    stride = min(width, 8)
    columns = source.reshape(-1, stride, len(source)//width)
    partial = np.einsum("ij,ijk->ik", weights.reshape(-1, stride), columns)
    return (partial % q).sum(axis=0) % q


def branch(module, source, q, width=1, t=None):
    n = len(source)
    if width == 1:
        t = q-1
        data = source % q
    else:
        data = fold(source, width, t, q)
    packed = data.astype(np.uint32)
    module.branch_square(packed, n, q, width, t)
    return packed.astype(np.int64)


def spread(retained, rho, q):
    return np.concatenate([retained*pow(4*pow(rho, j, q), -1, q) % q for j in range(4)])


def mont(x, q):
    low = ((x & (R-1))*(2-q)+H) % R-H
    # Each part fits even if x-low*q would overflow a signed sum.
    return (x >> 32)-((low*q) >> 32)


def transfer(u, square_mod, field, weights, radix, raw_tag=None):
    q, base, target, _ = field
    inverse = center(square_mod*(target*pow(base, -1, q) % q) % q, q)
    first_pass = mont(np.asarray(weights) @ u, q)
    sent = inverse-first_pass
    if raw_tag is not None:
        wrong = (raw_tag ^ sent) & 1
        sent -= np.where(sent >= 0, q, -q)*wrong
    previous = roll(sent)
    return mont(first_pass*center(radix, q)+previous, q), previous & 1


def inverse_tables(module, plan, j, image, bits):
    n = len(bits)
    u = np.empty((5, n), dtype=np.int64)
    for k, (p, base, _, _) in enumerate(plan.fields[:5]):
        raw = branch(module, image[k], p)
        u[k] = center(raw*pow(base, -1, p) % p, p)
    parity = np.bitwise_xor.reduce(u, axis=0) & 1
    parity[::2] ^= bits[:n//2] ^ bits[n//2:]
    v = np.empty((6, n), dtype=np.int64)
    for k, field in enumerate(plan.fields[5:]):
        q = field[0]
        raw = branch(module, image[5+k], q)
        tag = parity if k == 0 else None
        if k == j:
            # Keep this independent full result strictly on the comparison side.
            exact, _ = transfer(u, raw, field, plan.matrix[k], plan.radix)
            rho = coefficients(q)[0]
            retained = branch(module, image[5+k], q, 4, rho)
            assert np.array_equal(fold(raw, 4, rho, q), retained)
            raw = spread(retained, rho, q)
        v[k], incoming = transfer(u, raw, field, plan.matrix[k], plan.radix, tag)
        if k == 0:
            beta = incoming
    return u, v, beta, exact


def estimate(codec, y, u, v, tag):
    """Vector version of the direct wrapped dot, with intentional low-bit wrap."""
    high_bit = (tag ^ np.bitwise_xor.reduce(v, axis=0) ^ v[codec.j]) & 1
    scale = 1 << codec.bits
    acc = (high_bit << (31+codec.bits)) + scale//2
    inputs = [np.rint(y*SCALE).astype(np.int64), *u, *v]
    for x, w, bound in zip(inputs, codec.words, codec.limits, strict=True):
        assert np.max(np.abs(x)) <= bound
        # The low 32+bits bits are invariant under reduction modulo 2^64.
        acc += w*x
    return (acc >> codec.bits).astype(np.int32).astype(np.int64)


def exact_lifts(sample, provisional, full, q, g):
    """Choose the closest representative of the exact correction in each q class."""
    delta = (full-provisional) % q
    delta -= q*(delta*R-sample*q > H*q)
    assert np.max(np.abs(delta*R-sample*q)) < H*q//100
    product = rows(g, delta)
    assert np.all(product % q == 0)
    return product//q, delta


def alarm_counts(sample, g, expected):
    product = rows(g, sample)
    lifted = (product+H) >> 32
    residual = np.abs(product-lifted*R)
    errors = lifted-expected
    wrong = np.any(errors.reshape(4, -1) != 0, axis=0)
    low = (product+H) & (R-1)
    reports = []
    for limit in LIMITS:
        gap = (32-limit)*(H//32)
        flag = ((low+gap) & (R-1)) <= 2*gap
        assert np.array_equal(flag, residual >= limit*(H//32))
        flagged = np.any(flag.reshape(4, -1), axis=0)
        reports.append((int(flag.sum()), int(np.count_nonzero(wrong & ~flagged))))
    print("Alarm words and quiet bad quartets", reports, "peak", round(float(residual.max()/H), 7))
    return lifted, errors, np.array([count > 0 for count, _ in reports])


def alarm_roots(q, n):
    rho = coefficients(q)[0]
    widths = SUBGROUPS[q] if n == N else (16, 8)
    for width in widths:
        t = sibling_root(q, rho, width)
        if q == TARGETS[1][0] and n == N:
            yield width, pow(t, 9, q)
        yield width, t


def missed_pattern(q, width, t):
    pattern = {1_102_053_377: (0, 3, 243, 623, -185),
               1_092_616_193: (0, 1, 19, 1399, -1660)}[q]
    original = root(q, coefficients(q)[0], width)
    k = next(i for i in range(1, 2*width, 2) if pow(t, i, q) == original)
    errors = np.zeros(width, dtype=np.int64)
    for signed in pattern:
        turns, pos = divmod(k*abs(signed), width)
        errors[pos] = (-1 if signed < 0 else 1)*(-1)**turns
    return errors


def aliases():
    for q, width in TARGETS:
        rho, f, _ = coefficients(q)
        for w, t in alarm_roots(q, N):
            if w != width:
                continue
            errors = np.zeros(N, dtype=np.int64)
            errors[::N//w] = missed_pattern(q, w, t)
            assert np.abs(errors).sum() == 5 and not fold(errors, w, t, q).any()
            assert rows(f, errors).any()
            _, smaller = SUBGROUPS[q]
            narrow = sibling_root(q, rho, smaller)
            assert fold(errors, smaller, narrow, q).any()
            print("Weight-five alias missed and narrower check triggered", q, t)


def discrepancies(module, plan, q, source, lifts, errors):
    rho, f, _ = coefficients(q)
    alarms = []
    for width, t in alarm_roots(q, len(lifts)):
        observation = branch(module, source, q, width, t)
        gain = pow(2*plan.s*(T//q)*evaluate(f, -rho, q), -1, q)
        expected = (roll(observation, t) % q)*gain % q
        alarm = (fold(lifts, width, t, q)-expected) % q
        assert np.array_equal(alarm, fold(errors, width, t, q))
        alarms.append(int(np.count_nonzero(alarm)))
        print("Width, root, nonzero groups, maximum mass", width, t, alarms[-1],
              bucket_max(np.abs(errors), width))
    return alarms


def dot(columns, weights):
    return np.asarray(weights, dtype=np.int64) @ columns


def emit(plan, j, v, tag, draws, a):
    """Produce exact unscaled modular images and approximate 31-bit feedback."""
    c = plan.radix
    weights = [nearest(a*w*H*H, c) for w in plan.cofactors]
    hi = [nearest(w, H) for w in weights]
    lo = [w-z*H for w, z in zip(weights, hi, strict=True)]
    top = dot(v, hi)
    low = dot(v, lo)+(draws << 46)
    whole = nearest(a*T, c)
    fraction = nearest((a*T-whole*c)*H, c)
    reciprocal = nearest((1 << 48)*c, a*T)
    z = ((top >> 31)*reciprocal) >> 48
    level = -z-((z+tag-v.sum(axis=0)+v[j]) & 1)
    fixed = top+(low >> 31)+level*fraction
    carries = level*whole+(fixed >> 31)
    assert np.max(np.abs(level)) <= 10 and np.max(np.abs(carries)) <= 10_800_829
    normalized = ((fixed % H)-(draws << 15))/H
    previous = roll(carries)
    parity = (tag ^ previous) & 1
    planes = []
    for i, (q, _, _, _) in enumerate(plan.fields):
        if i < 5:
            y = dot(v, [center(a*w, q) for w in plan.cofactors])+level*center(a*T, q)
        else:
            y = v[i-5]*center(a*plan.cofactors[i-5], q)-carries*center(c, q)
        planes.append(((y+previous) % q).astype(np.int32))
    return planes, parity, normalized, level, carries


def inject(module, plan, codec, source, u, v, tag, full, y, draws, a, direct):
    """Move the real words onto a known alias before performing the wrapped dot."""
    j = codec.j
    q = plan.fixed[j]
    _, f, g = coefficients(q)
    width, t = next(alarm_roots(q, N))
    pattern = missed_pattern(q, width, t)
    expected = np.repeat(pattern, N//width)
    displacement = rows(f, pattern)
    jumps = np.array([nearest(int(x)*2*T*SCALE, q*plan.d*plan.radix)
                      for x in displacement], dtype=np.int64)
    trial = y+np.repeat(jumps, N//width)/SCALE
    sample = estimate(codec, trial, u, v, tag)
    exact, change = exact_lifts(sample, v[j], full, q, g)
    print("Injected maximum step in 17-bit units", int(np.abs(jumps).max()))
    lifts, errors, fired = alarm_counts(sample, g, exact)
    assert not fired.any()
    assert np.array_equal(errors, expected)
    assert np.array_equal(change, direct)
    assert np.max(np.abs(change))*2 <= q+sum(map(abs, f))
    assert np.array_equal(change+rows(f, errors), rows(f, lifts))
    assert np.max(np.abs(rows(g, sample)-lifts*R)) < H*5//8
    alarms = discrepancies(module, plan, q, source, lifts, errors)
    assert alarms[0] == 0 and all(alarms[1:])
    assert all(pow(plan.radix, N, p) != p-1 for p in plan.fixed if p != q)
    provisional = v[j].copy()
    v[j] = provisional+change
    clean = emit(plan, j, v, tag, draws, a)
    delta = rows(f, errors)
    v[j] += delta
    damaged = emit(plan, j, v, tag, draws, a)
    v[j] = provisional
    level_diff = damaged[3]-clean[3]
    assert not np.any(level_diff & 1)
    scaled = delta+q*(level_diff//2)
    assert 0 < int(np.max(np.abs(scaled))) < plan.radix//2
    differing = sum(int(np.count_nonzero(x != z)) for x, z in zip(clean[0], damaged[0], strict=True))
    print("Injected mass, nonzero scaled changes, differing plane words",
          int(np.abs(errors).sum()), int(np.count_nonzero(scaled)), differing)
    assert differing > 0


def test_step(module, lib, plan, codec, state, draws, a, label, events=None):
    image, bits, normalized = state
    j = codec.j
    q = plan.fixed[j]
    _, f, g = coefficients(q)
    n = len(bits)
    print("Step", label, plan.d, q, a, n)
    y = predict(lib, normalized, "scaled")
    reference = roll(real_square(lib, normalized))
    # Allow the original feedback error in every product before using the raw guard.
    assert np.mean(normalized**2) < .259
    slack = REFERENCE + n*8.1e-9
    assert np.max(np.abs(reference))+slack < float(GUARD)*T/(plan.d*plan.radix)
    assert np.max(np.abs(y-reference))+slack < .1
    u, v, tag, full = inverse_tables(module, plan, j, image, bits)
    sample = estimate(codec, y, u, v, tag)
    expected, direct = exact_lifts(sample, v[j], full, q, g)
    lifts, errors, fired = alarm_counts(sample, g, expected)
    wrong = int(np.count_nonzero(errors))
    print("Wrong decisions, absolute mass", wrong, int(np.abs(errors).sum()))
    alarms = discrepancies(module, plan, q, image[5+j], lifts, errors)
    if events is not None:
        events.append((bool(wrong), fired, bool(alarms[0])))
    if label == "padded0":
        inject(module, plan, codec, image[5+j], u, v, tag, full, y, draws, a, direct)
    changed = rows(f, lifts)
    assert np.array_equal(changed-direct, rows(f, errors))
    assert all(bool(count) == bool(wrong) for count in alarms)
    # A nonzero folded discrepancy requests a full q replay from immutable input.
    # No speculative carry or new draw may escape before the choice.
    if alarms[0]:
        field = plan.fields[5+j]
        raw = branch(module, image[5+j], q)
        replay, _ = transfer(u, raw, field, plan.matrix[j], plan.radix)
        _, changed = exact_lifts(sample, v[j], replay, q, g)
    assert np.array_equal(changed, direct)
    assert np.max(np.abs(changed))*2 <= q+sum(map(abs, f))
    v[j] += changed
    del u, y, reference, sample, expected, lifts, errors, changed, direct
    assert np.all((v[j]-full) % q == 0)
    output = emit(plan, j, v, tag, draws, a)
    # Confirm the level against the independent complete q representation.
    offset = (v[j]-full)//q
    v[j] = full
    reference_out = emit(plan, j, v, tag, draws, a)
    assert np.array_equal(output[3]+2*offset, reference_out[3])
    assert np.array_equal(output[4], reference_out[4])
    assert np.array_equal(output[1], reference_out[1])
    for observed, correct in zip(output[0], reference_out[0], strict=True):
        assert np.array_equal(observed, correct)
    difference = float(np.max(np.abs(output[2]-reference_out[2])))
    assert difference <= 1/H
    print("Restored" if alarms[0] else "Clean", "planes checked", 11*n,
          "normalized difference", difference)
    return output[:3], output[4]


def small(module, lib):
    rng = Random(SEED)
    for make in (first, second):
        for q, _ in TARGETS:
            plan, j, _ = weighted(make, q)
            codec = Predictor(plan, j, 1, False)
            n, c = 128, plan.radix
            digits = [rng.randint(-c//2, c//2) for _ in range(n)]
            planes = [np.asarray([x % t for x in digits], dtype=np.int32)
                      for t, *_ in plan.fields]
            bits = np.asarray([x & 1 for x in digits])
            state = planes, bits, np.asarray([x/c for x in digits])
            for a in (1, 3):
                before = plan.d*value(digits, c)
                raw = square(digits)
                for source, (t, *_) in zip(state[0], plan.fields, strict=True):
                    assert np.array_equal(branch(module, source, t), [x % t for x in raw])
                draws = np.asarray([8*rng.randrange(8192)+4 for _ in digits])
                state, carries = test_step(module, lib, plan, codec, state, draws, a, "short")
                # D is the unique value modulo 2T obtained from r and its predecessor.
                r = []
                for x in raw:
                    terms = [center(x*pow(p, -1, field[0]), field[0])*p
                             for p, field in zip(plan.parts, plan.fields[:5], strict=True)]
                    r.append(sum(terms))
                quotients = [(x-y)//plan.s for x, y in zip(raw, r, strict=True)]
                d = [plan.d*y+(-1 if i == 0 else 1)*quotients[i-1] for i, y in enumerate(r)]
                digits = [a*x-c*int(carries[i])+int(z)
                          for i, (x, z) in enumerate(zip(d, roll(carries), strict=True))]
                assert (plan.d*value(digits, c)-a*before**2) % (c**n+1) == 0
                assert np.array_equal(state[1], [x & 1 for x in digits])
                assert max(abs(F(y)-F(x, c)) for y, x in zip(state[2], digits, strict=True)) < F(4, 10**9)
                for plane, (t, *_) in zip(state[0], plan.fields, strict=True):
                    assert np.array_equal(plane, [x % t for x in digits])
    print("Independent short oracle passed")


def synthetic(plan, name):
    if name == "signs":
        signs = np.frombuffer(Random(SEED).randbytes(N), dtype=np.uint8)
        x = (signs & 1).astype(float)-.5
    else:
        theta = np.arange(N, dtype=float)*(np.pi/N)
        if name == "modes":
            phases = np.frombuffer(Random(20261223027).randbytes(262144), dtype=np.uint8) & 7
            theta += np.tile(phases*(np.pi/4), 8)
        x = (.625 if name == "modes" else .073)*np.cos(theta)
    numerator = np.rint(x*2**25).astype(np.int64)
    unit = plan.radix >> 25
    planes = [(numerator*(unit % q) % q).astype(np.int32) for q, *_ in plan.fields]
    return planes, numerator & (unit % 2), numerator*2.0**-25


def padded(plan):
    data = bytearray(20*N)
    exponent = int(head(SPAN) >> (SPAN-213))
    assert exponent >> 2 == 156871831
    x, _ = power_prefix(plan, exponent >> 2, False, data)
    words = np.frombuffer(data, dtype="<u4").reshape(-1, 5)
    planes = []
    for q, *_ in plan.fields:
        residue = words[:, 4].view("<i4").astype(np.int64)
        for i in range(3, -1, -1):
            residue = (residue*(R % q)+words[:, i]) % q
        planes.append(residue.astype(np.int32))
    state = planes, (words[:, 0] & 1).astype(np.int64), x
    return state, tuple(3 if exponent & mask else 1 for mask in (2, 1))


def physical(module, lib):
    rng = Random(SEED+1)
    events = []
    for name, make, field in (("wave", second, 0), ("wave", second, 1),
                              ("modes", second, 1), ("signs", second, 1), ("padded", first, 1)):
        q = TARGETS[field][0]
        plan, j, _ = weighted(make, q)
        codec = Predictor(plan, j, 1, False)
        if name == "padded":
            state, factors = padded(plan)
        else:
            state = synthetic(plan, name)
            factors = (1, 3, 1) if (name, field) == ("wave", 1) else (1,)
        for i, a in enumerate(factors):
            draws = np.frombuffer(rng.randbytes(2*N), dtype="<u2").astype(np.int64)
            draws = (draws & 65528)+4
            state, _ = test_step(module, lib, plan, codec, state, draws, a, name+str(i), events)
        del state
    dirty, scalar, folded = map(np.asarray, zip(*events, strict=True))
    assert len(events) == 8 and dirty.sum() == 2 and np.array_equal(dirty, folded)
    print("Physical steps, dirty, folded triggers", len(events), dirty.sum(), folded.sum())
    print("Residual thresholds /32", LIMITS, "missed dirty", (~scalar[dirty]).sum(axis=0),
          "flagged clean", scalar[~dirty].sum(axis=0))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    aliases()
    with TemporaryDirectory() as folder:
        module = integer_library(folder)
        library = native(folder)
        small(module, library)
        physical(module, library)
