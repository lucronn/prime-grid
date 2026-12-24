"""Physical prediction margins and reduced-ring checks for retaining one quarter."""

from collections import Counter
from fractions import Fraction as F
from random import Random
from tempfile import TemporaryDirectory

from gmpy2 import mpz
import numpy as np

from gfn_aligned_carry import paired
from gfn_discovery_interval_repair import roots
from gfn_discovery_ordinary import head
from gfn_discovery_parity_check import GUARD, R, center, mont, nearest, output_limit
from gfn_discovery_parity_schedule import exponent_head
from gfn_discovery_plane_witness import digits
from gfn_discovery_quarter_mask import (
    N, PRIMES, branch_factor, evaluate, first, multiply, norm_adjoint, second,
)
from gfn_discovery_real_lift import T, native, real_square
from gfn_dither import dot, shift, square, value


H = R//2
TARGETS = ((1_102_053_377, 1024), (1_092_616_193, 2048))
SEED = 20261223021
REFERENCE = 1.59e-8
FIXED_ERROR = 10


def coefficients(q):
    rho = roots(q)[0]
    f = branch_factor(q, rho)
    norm, g = norm_adjoint(f)
    assert norm == q
    return rho, f, g


def prefix(plan):
    """Two signed expansions of the same residue after 27 updates."""
    bits = exponent_head(plan) if plan.d == 484 else head(plan)
    return power_prefix(plan, int(bits[:28], 2), plan.d == 538)


def power_prefix(plan, exponent, reduced_expected, signed_words=None):
    """Convert a power of 3 to both signed expansions, checking the reduction."""
    c, d = plan.radix, plan.d
    if signed_words is not None:
        assert len(signed_words) == 20*N and c < 1 << 159
    powers = [mpz(c)]
    while 2**len(powers) < N:
        powers.append(powers[-1]**2)
    modulus = powers[-1]**2+1
    quotient, residue = divmod(mpz(3)**exponent, modulus)
    del modulus
    whole, remainder = divmod(residue, d)
    del residue
    assert bool(quotient) == reduced_expected
    remainder = int(remainder)
    stream = digits(whole, powers, len(powers))
    del whole
    rng = Random(SEED+d)
    draws = np.frombuffer(rng.randbytes(2*N), dtype="<u2")
    redrawn = np.empty(N)
    centered = np.empty(N)
    outgoing = balanced = 0
    check = (1 << 61)-1
    place = 1
    reduced = 0
    for i, word in enumerate(stream):
        if i == N-1:
            word -= remainder*plan.s
        reduced = (reduced + place*word) % check
        place = place*c % check
        draw = (int(draws[i]) & 65528)+4
        h = (65536*word+draw*c)//(65536*c)
        b = (2*word+c)//(2*c)
        x, y = word-c*h+outgoing, word-c*b+balanced
        if i == 0:
            x0, y0 = x, y
        assert abs(x) <= c and abs(y) <= c
        redrawn[i], centered[i] = x/c, y/c
        if signed_words is not None:
            signed_words[20*i:20*i+20] = int(x).to_bytes(20, "little", signed=True)
        outgoing, balanced = h, b
    assert i+1 == N and abs(x0-outgoing) <= c and abs(y0-balanced) <= c
    redrawn[0] = (x0-outgoing)/c
    if signed_words is not None:
        signed_words[:20] = int(x0-outgoing).to_bytes(20, "little", signed=True)
    centered[0] = (y0-balanced)/c
    assert (d*reduced+(remainder+int(quotient % check))*(place+1)) % check == pow(3, exponent, check)
    print("Prefix d, exponent, remainder, reduced", d, exponent, remainder, reduced)
    return redrawn, centered


def rows(f, a):
    """Apply a constant quartic product to all signed blocks."""
    return np.stack(multiply(f, a.reshape(4, -1))).reshape(-1)


def bucket_max(weight, width):
    return int(weight.reshape(width, -1).sum(axis=0).max())


def sharp_misses(error, ratio):
    """A wrong feasible point within the unique decoding cube forces an error."""
    q = TARGETS[0][0]
    rho, f, _ = coefficients(q)
    e = (error.reshape(4, -1)*q/ratio).T
    # Include both the fixed-point and the binary64 geometry oracle projections.
    uncertainty = q*(REFERENCE/ratio+FIXED_ERROR/H)+0.000003
    points = e[np.max(np.abs(e), axis=1)+uncertainty >= 181]
    wrong = close = 0
    for _ in range(4):
        assert evaluate(f, rho, q) == 0 and max(map(abs, f)) == 181
        for sign in (-2, 2):
            distance = np.max(np.abs(points-sign*np.asarray(f)), axis=1)
            wrong += int(np.count_nonzero(distance+uncertainty < 181))
            close += int(np.count_nonzero(distance+uncertainty < 0.75*181))
        f = (-f[-1], *f[:-1])
    assert close <= wrong <= len(points)
    print("Box outside possible, forced wrong, inside 75 percent", len(points), wrong, close)


def panel(lib, name, x, ratio):
    assert np.max(np.abs(x)) <= 1 and ratio >= 5450
    energy = np.mean(x*x)
    assert energy < 0.259
    exact = real_square(lib, x)
    peak = np.max(np.abs(exact))
    assert peak+REFERENCE < float(GUARD)*ratio
    if name == "signs":
        for i in (0, 17, N//2-1, N-1):
            forward = np.sum(x[:i+1]*x[i::-1])
            backward = np.sum(x[i+1:]*x[:i:-1])
            assert abs(forward-backward-exact[i]) < REFERENCE
    error = real_square(lib, x, True)-exact
    error = np.roll(error, 1)
    error[0] *= -1
    max_error = np.max(np.abs(error))
    assert peak+max_error < 8000
    print("Panel, energy, raw, scalar", name, round(float(energy), 7),
          round(float(peak), 6), round(float(max_error), 10))
    sharp_misses(error, ratio)
    escapes = []
    for q, width in TARGETS:
        rho, f, g = coefficients(q)
        # Retaining a second root permits the product of two omitted factors.
        missing = [branch_factor(q, r) for r in roots(q)[2:]]
        half = multiply(*missing)
        half_bound = sum(map(abs, half))*((max_error+REFERENCE)/ratio+FIXED_ERROR/H)
        assert half_bound < 1
        full_wrong = np.count_nonzero((np.abs(error)-REFERENCE)*q > ratio)
        y = rows(g, error)/ratio
        bound = sum(map(abs, g))*(REFERENCE/ratio+FIXED_ERROR/H)+1e-9
        size = np.abs(y)
        low = np.maximum(0, np.floor((size+1-bound)*0.5))
        high = np.floor((size+1+bound)*0.5)
        misses = int(np.count_nonzero(low))
        possible = int(np.count_nonzero(high))
        residual = np.abs(y-2*np.rint(y*0.5))
        hidden = np.count_nonzero((low > 0) & (residual+bound < 0.75))
        escapes.append(int(hidden))
        bad = np.any(low.reshape(4, -1) > 0, axis=0)
        quiet = np.all(residual.reshape(4, -1)+bound < 0.75, axis=0)
        hidden_blocks = np.count_nonzero(bad & quiet)
        flags = np.count_nonzero(residual-bound > 0.75)
        print("Bounds", q, int(full_wrong), round(float(np.max(size)), 6),
              misses, possible, int(hidden), int(hidden_blocks), int(flags), bucket_max(low, width),
              bucket_max(high, width), bucket_max(low, 128 if width == 1024 else 64),
              bucket_max(high, 128 if width == 1024 else 64), round(float(half_bound), 6))
    return min(escapes)


def adversarial(lib):
    plan = second()
    rate = T/(plan.d*plan.radix)
    angle = np.arange(N, dtype=float)*(np.pi/N)
    for frequency in (1, 3, 17, 513, 65537):
        for phase in (0, 0.43):
            x = np.cos(frequency*angle+phase)*.073
            x = np.rint(x*2**25)*2**-25
            if panel(lib, f"coherent {frequency} {phase}", x, rate):
                return


def physical(lib):
    signs = np.frombuffer(Random(SEED).randbytes(N), dtype=np.uint8)
    panel(lib, "signs", (signs & 1).astype(float)-0.5, 5450)
    raw = np.frombuffer(Random(SEED+1).randbytes(4*N), dtype="<u2")
    panel(lib, "triangle", (raw[:N].astype(float)-raw[N:])/65536, 5450)
    wave = np.cos(np.arange(N, dtype=float)*(np.pi/N))/16
    # Freeze the generated wave on a binary grid.
    wave = np.rint(wave*2**25)*2**-25
    for rate in (5450, T/(second().d*second().radix)):
        panel(lib, f"wave {rate:.3f}", wave, rate)
    adversarial(lib)
    for plan in (first(), second()):
        ratio = T/(plan.d*plan.radix)
        redraw, balanced = prefix(plan)
        panel(lib, f"{plan.d} redraw", redraw, ratio)
        panel(lib, f"{plan.d} balanced", balanced, ratio)


def inverse(plan, q, rho, raw, image, bits, alternate, stats):
    """Use the selected q evaluation(s) and all ten other fields."""
    n = len(raw)
    rows = [[] for _ in raw]
    for column, (t, base, target, scale) in enumerate(plan.fields):
        if image is None:
            fixed = target*pow(base, -1, t) % t
            source = [w*fixed % t for w in raw]
        else:
            fixed = (N//8)*pow(R, -1, t) % t
            source = [w*fixed % t for w in square(image[column])]
            assert all((x*base-y*target) % t == 0 for x, y in zip(source, raw, strict=True))
        if t == q:
            # Set omitted evaluations to zero in the inverse four-point map.
            selected = rho if isinstance(rho, tuple) else (rho,)
            assert selected and set(selected) <= set(roots(t))
            width = n//4
            for i in range(width):
                block = source[i::width]
                retained = {r: evaluate(block, r, t) for r in selected}
                spread = [sum(y*pow(4*pow(r, j, t), -1, t) for r, y in retained.items()) % t
                          for j in range(4)]
                assert all(evaluate(spread, r, t) == retained.get(r, 0) for r in roots(t))
                source[i::width] = spread
        limit = output_limit(t)
        for row, x in zip(rows, source, strict=True):
            w = center(x, t)
            other = w-t if w >= 0 else w+t
            if alternate and abs(other) <= limit:
                w = other
                stats["alternate words"] += 1
            assert abs(w) <= limit
            row.append(w)
    data = [plan.transport(row, bit, stats) for row, bit in zip(rows, bits, strict=True)]
    words, parities = [], []
    for i, (_, p, _) in enumerate(data):
        incoming = data[i-1][2]
        if i == 0:
            incoming = [-x for x in incoming]
        v = [mont(x*center(plan.radix, t)+w, t)
             for x, w, t in zip(p, incoming, plan.fixed, strict=True)]
        words.append(v)
        parities.append(incoming[0] & 1)
    return [row[:5] for row in rows], words, parities


def split(weight):
    top = round(weight)
    low = round((weight-top)*R)
    assert -H <= low < H
    return top, low


def predict(plan, u, v, parity, prediction):
    weights = [F(H*plan.d*plan.radix, (1 << 17)*T)]
    weights += [F(H*plan.d*w, T) for w in plan.parts]
    weights += [F(-H*w, T) for w in plan.cofactors]
    terms = [split(w) for w in weights]
    assert all(top == 0 for top, _ in terms[1:6])
    packed = []
    for x, first_words, second_words, bit in zip(shift(prediction), u, v, parity, strict=True):
        # One high bit carries the parity of the missing integer.
        z = 6 + H*((bit-sum(second_words)) & 1)
        values = [round(float(x)*(1 << 17))]+first_words+second_words
        assert all(abs(y) < 1 << 30 for y in values)
        for w, (top, low) in zip(values, terms, strict=True):
            z += top*w + ((low*w) >> 32)
        packed.append(center(z, R))
    return packed


def repair(plan, q, f, g, packed, v):
    stride = len(v)//4
    j = plan.fixed.index(q)
    k = plan.cofactors[j]//(T//q)
    assert k in (1, 3) and q % 3 == 2
    for start in range(stride):
        lifted = multiply(g, packed[start::stride])
        assert max(map(abs, lifted)) < 1 << 63
        even = [2*nearest(x, R) for x in lifted]
        adjusted = multiply(f, even)
        for row, delta in zip(v[start::stride], adjusted, strict=True):
            delta = center(delta, R)
            assert abs(delta)*1000 < 1001*q
            change = center(delta, q)
            if k == 3:
                change = (change+q*center(change, 3))//3
            assert abs(change) <= q//2 and (change*k-delta) % q == 0
            row[j] = center(row[j]+change, q)


def emit(plan, a, words, parities, draws, expected, stats):
    """Use projection low words as the real input to the next square."""
    c = plan.radix
    weights = [nearest(a*w*H*H, c) for w in plan.cofactors]
    hi = [nearest(w, H) for w in weights]
    lo = [w-t*H for w, t in zip(weights, hi, strict=True)]
    whole = nearest(a*T, c)
    fraction = nearest((a*T-whole*c)*H, c)
    reciprocal = nearest((1 << 48)*c, a*T)
    outputs, normalized = [], []
    for v, bit, draw in zip(words, parities, draws, strict=True):
        top, bottom = paired(v, hi), paired(v, lo)
        scaled = (top >> 31)*reciprocal
        assert abs(scaled) < 1 << 63 and abs(bottom+(draw << 46)) < 1 << 63
        z = scaled >> 48
        level = -z-((z+bit-sum(v)) & 1)
        fixed = top+((bottom+(draw << 46)) >> 31)+level*fraction
        h = level*whole+(fixed >> 31)
        assert abs(fixed) < 1 << 63 and abs(level) <= 13 and abs(h) <= 10_800_829
        exact = dot(v, plan.cofactors)+T*level
        assert (exact & 1) == bit
        normalized.append(((fixed % H)-(draw << 15))/H)
        outputs.append((exact, v, level, h, bit))
    assert expected == [row[0] for row in outputs]
    digits_out, next_bits, image = plan.emit(outputs, a, stats)
    assert all(abs(F(x)-F(y, c)) < F(4, 10**9)
               for x, y in zip(normalized, digits_out, strict=True))
    return digits_out, next_bits, image, normalized


def update(plan, q, raw, bits, image, prediction, a, alternate, rng, stats, stress=False):
    rho, f, g = coefficients(q)
    n = len(raw)
    assert max(map(abs, raw)) <= GUARD*plan.s*T and bits == [x & 1 for x in raw]
    u, v, parities = inverse(plan, q, rho, raw, image, bits, alternate, stats)
    packed = predict(plan, u, v, parities, prediction)
    r = [dot(row, plan.parts) for row in u]
    b = [(x-y)//plan.s for x, y in zip(raw, r, strict=True)]
    expected = [plan.d*x+y for x, y in zip(r, shift(b), strict=True)]
    assert parities == [x & 1 for x in expected]
    # Check the actual fixed-point error modulo two, before multiplication.
    for i, w in enumerate(packed):
        p = F(expected[i]-dot(v[i], plan.cofactors), T)
        delta = (F(float(prediction[i-1]))-F(raw[i-1], plan.radix**2))*plan.d*plan.radix/T
        difference = H*(p-(p.numerator & 1)+(delta if i else -delta))-w
        assert abs(difference-R*round(difference/R)) < FIXED_ERROR
    if stress:
        rate = T/(plan.radix*plan.d)
        norm = sum(map(abs, g))
        for displace in (0.9, 1.1):
            displaced = list(prediction)
            for j, weight in enumerate((g[0], -g[3], -g[2], -g[1])):
                i = j*(n//4)
                sign = 1 if (weight > 0) ^ (i == 0) ^ alternate else -1
                displaced[i-1] += sign*displace*rate/norm
            trial = [row.copy() for row in v]
            repair(plan, q, f, g, predict(plan, u, trial, parities, displaced), trial)
            correct = all((x-dot(row, plan.cofactors)) % T == 0
                          for x, row in zip(expected, trial, strict=True))
            assert correct == (displace < 1)
            stats["near threshold" if correct else "above threshold"] += 1
        changed = list(prediction)
        changed[-1] *= -1
        trial = [row.copy() for row in v]
        repair(plan, q, f, g, predict(plan, u, trial, parities, changed), trial)
        assert any((x-dot(row, plan.cofactors)) % T for x, row in zip(expected, trial, strict=True))
        stats["reversed wrap"] += 1
    repair(plan, q, f, g, packed, v)
    draws = [4, 65532]+[rng.randrange(8192)*8+4 for _ in range(n-2)]
    state = emit(plan, a, v, parities, draws, expected, stats)
    assert (value(state[0], plan.radix)-a*plan.d*value(raw, plan.radix)) % (plan.radix**n+1) == 0
    stats["seeds" if image is None else "steps"] += 1
    stats["words"] += n
    return state


def connected(lib):
    rng = Random(SEED+2)
    stats = Counter()
    for plan in first(), second():
        c = plan.radix
        assert plan.t == T and F(T, plan.d*c) < 7000
        for n in (8, 32, 64):
            limit = int(GUARD*plan.s*T)
            raw = [limit, -limit, limit-1, 1-limit, 0, 1, -1]
            raw += [rng.randint(-limit, limit) for _ in range(n-8)]+[limit]
            for q, _ in TARGETS:
                for alternate in (False, True):
                    for a in (1, 3):
                        state = update(plan, q, raw, [x & 1 for x in raw], None,
                                       [x/(c*c) for x in raw], a, alternate, rng, stats, True)
                        for factor in (a, 1, 3, 3, 1, 3):
                            x, bits, image, normalized = state
                            before = plan.d*value(x, c)
                            parity = [0 if i & 1 else bits[i//2]^bits[i//2+n//2] for i in range(n)]
                            prediction = real_square(lib, normalized, True)
                            state = update(plan, q, square(x), parity, image, prediction,
                                           factor, alternate, rng, stats)
                            assert (plan.d*value(state[0], c)-factor*before**2) % (c**n+1) == 0
    assert stats["steps"] == 288 and stats["words"] == 11648
    print("Connected", dict(stats))


def bounds():
    # The physical runs restrict |prediction| < 8192 and 5450 <= rate < 7000.
    fixed_error = F(12, 2) + F(12, 8) + F(H, (1 << 18)*5450) + F(65*H, T)
    assert fixed_error < FIXED_ERROR
    cap = max(output_limit(t) for t in PRIMES[6:])
    for t in PRIMES[:6]:
        first_word = (5*cap*(t//2)+H*t)//R
        sent = max(first_word+output_limit(t), t)
        assert sent < H and (first_word*(t//2)+sent+H*t)//R < 690_000_000
    mass = 6*690_000_000
    assert mass+2*10_800_829 < R
    projection = F(mass, 2*H**2)+F(13, 2*H)+F(1, H)
    assert projection+F(10_800_829, first().radix) < F(4, 10**9)
    assert mass*(H//2) + (65532 << 46) < 1 << 63
    for plan in first(), second():
        c = plan.radix
        assert plan.t == T and max(output_limit(t) for t in PRIMES) < H//2
        assert F(T, plan.d*c) >= 5450
        assert max(F(3*x, c) for x in plan.cofactors) < F(1, 16)
        assert sum(F(690_000_000*x, T) for x in plan.cofactors) < 13
        assert max(F(plan.d*x*H, T) for x in plan.parts) < F(1, 2)
        for a in (1, 3):
            mu = F(a*T, c)
            # Compare reconstructed W/T to its exact ratio.
            err = 1 + F(mass, 2*H) + F(mass, 2*H**2)
            top = 13*mu+err
            assert F(9951, 10000)+err/mu+top/(1 << 49) < 1
            assert top*(F(1 << 48, mu)+1) < 1 << 63
            assert (top+15)*H < 1 << 63
    print("Fixed units and feedback upper bounds", float(fixed_error), float(projection))
    for q, width in TARGETS:
        rho, f, g = coefficients(q)
        row = sum(map(abs, g))
        acceptable = 5450*(F(1, row)-F(FIXED_ERROR, H))
        assert row*H < 1 << 63 and sum(map(abs, f)) < q//1000
        print("Field, root, F, G, raw threshold", q, rho, f, g, float(acceptable))
    field = 4096*(641+591+1286)
    budget = F(3*field*32, 4*N)
    # Credit a high-word multiply-accumulate and a wide MAC just one unit each.
    core = 12+7+3+4+4+6
    assert core == 36 and budget == F(3777, 32)
    print("Gross units, two direct schedules before extras", float(budget), 83+core, 73+core)
    for q, width in TARGETS:
        overhead = F(field*32, width*N)+12+F(128, width)
        print("Field, width, extra check, optimistic radix-four subtotal",
              q, width, float(overhead), float(overhead+73+core))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the arithmetic assertions")
    bounds()
    with TemporaryDirectory() as folder:
        library = native(folder)
        connected(library)
        physical(library)
