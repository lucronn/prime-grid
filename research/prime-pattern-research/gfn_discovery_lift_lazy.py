"""Check the even q cofactor, the retained image and the carry-only ambiguity."""

from collections import Counter
from fractions import Fraction
from random import Random
from tempfile import TemporaryDirectory

from gfn_aligned_carry import paired
from gfn_discovery_lift_quarters import (
    H, PRIMES, TARGETS, coefficients, inverse, predict,
)
from gfn_discovery_parity_check import GUARD, N, R, center, mont, nearest, output_limit
from gfn_discovery_quarter_mask import evaluate, first, multiply, second
from gfn_discovery_real_lift import T, native, real_square
from gfn_dither import dot, shift, square, value


SEED = 20261223481
MINIMIZERS = {
    1_102_053_377: (-181, -46, -5, -5),
    1_092_616_193: (-168, -9, -49, -144),
}


def weighted(make_plan, q):
    """Change only the q spread and its corresponding row in the first transfer."""
    plan = make_plan()
    j = plan.fixed.index(q)
    assert j != 0  # The parity tag goes through field zero.
    unit = T//q
    k = plan.cofactors[j]//unit
    ratio = k*pow(2, -1, q) % q
    plan.cofactors[j] = 2*unit
    plan.matrix[j] = [center(ratio*w, q) for w in plan.matrix[j]]
    _, base, target, scale = plan.fields[5+j]
    assert base == k*unit*plan.s and target == R
    plan.fields[5+j] = (q, 2*unit*plan.s, target, scale)
    return plan, j, ratio


def fold(values, rho, q):
    width = len(values)//4
    return [evaluate(values[i::width], rho, q) for i in range(width)]


def check_input(plan, j, ratio, rho, image, raw):
    """Independently verify each inverse observation from the preceding image."""
    for col, ((t, base, target, _), plane) in enumerate(zip(plan.fields, image, strict=True)):
        gain = (N//8)*pow(R, -1, t) % t
        weight = target*pow(base, -1, t) % t
        reference = [x*weight % t for x in raw]
        if col == 5+j:
            # Square only the retained branch in X^width = rho.
            packet = fold(plane, rho, t)
            width = len(packet)
            observed = [0]*width
            for i, x in enumerate(packet):
                for k, y in enumerate(packet):
                    wrap, pos = divmod(i+k, width)
                    observed[pos] += x*y*(rho if wrap else 1)
            assert [x*gain*ratio % t for x in observed] == fold(reference, rho, t)
        else:
            assert [x*gain % t for x in square(plane)] == reference


def byte_product(f, b, samples, q):
    """One packed signed byte dot per row, with the high product as accumulator."""
    result = []
    for index, sample in enumerate(samples):
        weights = [f[index-k] if k <= index else -f[index-k] for k in range(4)]
        high = (-q*sample) >> 32
        packed = high+sum(center(w, 256)*center(x, 256) for w, x in zip(weights, b))
        result.append(center(packed, 256)-high)
    return tuple(result)


def correct(q, f, g, samples):
    lifted = multiply(g, samples)
    assert max(map(abs, lifted)) < 1 << 63
    b = tuple(nearest(x, R) for x in lifted)
    change = multiply(f, b)
    assert change == byte_product(f, b, samples, q)
    assert 2*max(map(abs, change)) <= q+sum(map(abs, f))
    return change


def projection(plan, j, rows, bits, draws, a):
    """The even cofactor contributes no parity to the level decision."""
    c = plan.radix
    weights = [nearest(a*w*H*H, c) for w in plan.cofactors]
    hi = [nearest(w, H) for w in weights]
    lo = [w-t*H for w, t in zip(weights, hi)]
    whole = nearest(a*T, c)
    fraction = nearest((a*T-whole*c)*H, c)
    reciprocal = nearest((1 << 48)*c, a*T)
    outputs, normalized = [], []
    for v, bit, draw in zip(rows, bits, draws, strict=True):
        top, low = paired(v, hi), paired(v, lo)+(draw << 46)
        scaled = (top >> 31)*reciprocal
        assert max(abs(low), abs(scaled)) < 1 << 63
        z = scaled >> 48
        level = -z-((z+bit-sum(v)+v[j]) & 1)
        fixed = top+(low >> 31)+level*fraction
        h = level*whole+(fixed >> 31)
        exact = dot(v, plan.cofactors)+T*level
        assert (exact & 1) == bit and abs(level) <= 10
        assert abs(fixed) < 1 << 63 and abs(h) <= 10_800_829
        outputs.append((exact, v, level, h, bit))
        normalized.append(((fixed % H)-(draw << 15))/H)
    return outputs, normalized


def update(params, raw, image, prediction, a, alternate, draws, stats):
    plan, j, ratio = params
    q = plan.fixed[j]
    rho, f, g = coefficients(q)
    assert max(map(abs, raw)) <= GUARD*plan.s*T
    if image is not None:
        check_input(plan, j, ratio, rho, image, raw)
    # Synthesize the uniquely checked observations with the original inverse.
    bits = [x & 1 for x in raw]
    u, v, parity = inverse(plan, q, rho, raw, None, bits, alternate, stats)
    original = [tuple(row) for row in v]
    provisional = [row[j] for row in v]
    # The existing predictor XORs all six words. Cancel the jth XOR here.
    tags = [bit ^ (word & 1) for bit, word in zip(parity, provisional)]
    samples = predict(plan, u, v, tags, prediction)
    width = len(raw)//4
    for start in range(width):
        change = correct(q, f, g, samples[start::width])
        for row, delta in zip(v[start::width], change):
            row[j] += delta
    outputs, normalized = projection(plan, j, v, parity, draws, a)
    r = [dot(row, plan.parts) for row in u]
    incoming = shift([(x-y)//plan.s for x, y in zip(raw, r)])
    expected = [plan.d*x+y for x, y in zip(r, incoming)]
    assert expected == [row[0] for row in outputs]
    digits, next_bits, image = plan.emit(outputs, a, stats)
    c = plan.radix
    assert (value(digits, c)-a*plan.d*value(raw, c)) % (c**len(raw)+1) == 0
    assert all(abs(Fraction(x)-Fraction(y, c)) < Fraction(4, 10**9)
               for x, y in zip(normalized, digits))
    carries = [row[3] for row in outputs]
    scale = plan.fields[5+j][-1]
    weights = [center(w*R*scale, q) for w in (a*plan.cofactors[j], -c, 1)]
    lazy = [mont(dot(words, weights), q)
            for words in zip(provisional, carries, shift(carries))]
    assert max(map(abs, lazy)) < q
    assert fold(lazy, rho, q) == fold(image[5+j], rho, q)
    image[5+j] = lazy
    if provisional != [row[j] for row in v]:
        # Suppress just the correction while preserving the level and carries.
        for t, *_ in plan.fields[:5]:
            assert any((a*(row[j]-word)*plan.cofactors[j]) % t
                       for row, word in zip(v, provisional))
        stats["failed omissions"] += 1
    stats["words"] += len(raw)
    observations = (u, original, parity, [row[2] for row in outputs], carries)
    return digits, next_bits, image, normalized, observations


def collision(params):
    plan, j, _ = params
    q = plan.fixed[j]
    rho, _, _ = coefficients(q)
    w = MINIMIZERS[q]
    assert evaluate(w, rho, q) == 0
    radius = Fraction(max(map(abs, w))*(T//q), plan.radix)
    if plan.d == 484:
        assert radius > Fraction(1, 2)
        return
    assert radius < Fraction(32764, 65536)
    pair = []
    for sign in (-1, 1):
        raw = [0]*8
        raw[::2] = [plan.s*(1+sign*(T//q)*x) for x in w]
        prediction = [x/plan.radix**2 for x in raw]
        pair.append(update(params, raw, None, prediction, 1, False, [32764]*8, Counter()))
    left, right = pair
    assert left[-1] == right[-1] and left[-1][-1] == [0]*8
    assert left[1] == right[1] and left[2][5:] == right[2][5:]
    assert all(x != y for x, y in zip(left[2][:5], right[2][:5]))
    print("Shared level and zero carries", q, float(radius), left[-1][-2])


def bounds(plan, j, rng):
    q = plan.fixed[j]
    _, f, g = coefficients(q)
    assert sum(map(abs, f)) <= 251 and sum(map(abs, g))*H < 1 << 63
    for _ in range(512):
        correct(q, f, g, [rng.choice((-H, H-1, rng.randrange(-H, H))) for _ in f])
    cap = max(output_limit(t) for t in PRIMES[6:])
    limits = []
    for t in plan.fixed:
        top = (5*cap*(t//2)+H*t)//R
        sent = max(top+output_limit(t), t)
        assert sent < H
        limits.append((top*abs(center(plan.radix, t))+sent+H*t)//R)
    limits[j] += (q+sum(map(abs, f)))//2
    mass = sum(limits)
    assert mass <= 4_140_000_000 and mass+13+2*10_800_829 < R
    assert dot(limits, plan.cofactors) < 10*T
    for a in (1, 3):
        weights = [nearest(a*x*H*H, plan.radix) for x in plan.cofactors]
        hi = [nearest(x, H) for x in weights]
        lo = [x-y*H for x, y in zip(weights, hi)]
        for row in (hi, lo):
            assert all(x+abs(row[i ^ 1]) < H for i, x in enumerate(limits))
        assert max(limits)+max(PRIMES)//2 < H
    print("Bound d, q, q word, mass", plan.d, q, limits[j], mass)


def run(lib):
    stats = Counter()
    rng = Random(SEED)
    for make_plan in first, second:
        for q, _ in TARGETS:
            params = weighted(make_plan, q)
            plan, j, _ = params
            bounds(plan, j, rng)
            collision(params)
            c = plan.radix
            limit = int(GUARD*plan.s*T)
            for n in (8, 32, 64):
                for alternate in (False, True):
                    for a in (1, 3):
                        raw = [limit, -limit, 1-limit, limit-1, 0, 1, -1]
                        raw += [rng.randint(-limit, limit) for _ in range(n-7)]
                        predicted = [x/c**2 for x in raw]
                        image = None
                        for factor in (a, 1, 3, 3, 1, 3, 1):
                            if image is None:
                                stats["seeds"] += 1
                            else:
                                stats["steps"] += 1
                                raw = square(digits)
                                assert [x & 1 for x in raw] == [
                                    0 if i & 1 else parity[i//2] ^ parity[i//2+n//2]
                                    for i in range(n)]
                                predicted = real_square(lib, normalized, True)
                            draws = [4, 65532]+[8*rng.randrange(8192)+4 for _ in range(n-2)]
                            state = update(params, raw, image, predicted, factor, alternate, draws, stats)
                            digits, parity, image, normalized, _ = state
    assert stats["seeds"] == 48 and stats["steps"] == 288 and stats["words"] == 11_648
    assert stats["failed omissions"] == 336
    print("Replay", dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the arithmetic assertions")
    with TemporaryDirectory() as folder:
        run(native(folder))
