"""Check a wrapped predictor and a variant sharing five terms with the carry."""

from collections import Counter
from fractions import Fraction as F
from random import Random
from tempfile import TemporaryDirectory

from gfn_aligned_carry import paired
from gfn_discovery_lift_lazy import check_input, correct, projection, weighted
from gfn_discovery_lift_quarters import H, PRIMES, TARGETS, coefficients, inverse, predict
from gfn_discovery_parity_check import GUARD, R, center, nearest, nonsquare, output_limit
from gfn_discovery_quarter_mask import first, second
from gfn_discovery_real_lift import T, native, real_square
from gfn_dither import dot, shift, square, value


SEED = 20261223053
SCALE = 1 << 17
MASK = (1 << 64)-1


def precision(weights):
    """Largest binary scale for signed 32-bit constants of either sign."""
    return max(m for m in range(32) if all(-H <= round(w*(1 << m)) < H for w in weights))


def bounds(plan):
    cap = max(output_limit(t) for t in PRIMES[6:])
    limits = [1 << 30]+[output_limit(t) for t, *_ in plan.fields[:5]]
    for t in plan.fixed:
        top = (5*cap*(t//2)+H*t)//R
        sent = max(top+output_limit(t), t)
        limits.append((top*abs(center(plan.radix, t))+sent+H*t)//R)
    assert max(limits[1:]) < 1 << 30
    return limits


def eligible():
    # Bound the three kinds of weights over the original eligible range.
    fixed, variable = PRIMES[:6], PRIMES[6:]
    assert max(nonsquare(t) for t in variable) == 13
    limits = [F(H, SCALE*5450), F(13*H, min(variable)*5450)]
    limits += [F(H*max(2, nonsquare(t)), t) for t in fixed]
    assert precision(limits) == 27
    generic = F(1, 2)+F(H, 2*SCALE*5450)+F(65*H, T)+F(12 << 30, 1 << 28)
    assert generic < 51
    for q, _ in TARGETS:
        assert generic*sum(map(abs, coefficients(q)[2])) < H//4
    print("Universal direct fractional bits", precision(limits))


class Predictor:
    def __init__(self, plan, j, a, share):
        self.j = j
        self.share = share
        c = plan.radix
        mu = F(a*T, c)
        rate = F(T, plan.d*c)
        self.extra = 5 if a == 1 else 4
        block = H >> self.extra
        full = [nearest(a*v*H*H, c) for v in plan.cofactors]
        self.hi = [nearest(x, block) for x in full]
        self.lo = [x-h*block for x, h in zip(full, self.hi, strict=True)]
        weights = [H/(SCALE*rate)]+[F(H*plan.d*v, T) for v in plan.parts]
        fixed = [F(-H*v, T) for v in plan.cofactors]
        weights += fixed
        limits = bounds(plan)
        # Nearest-integer output, quantized predictor input, neglected J r term.
        error = F(1, 2)+H/(2*SCALE*rate)+F(65*H, T)
        self.drop = 0
        if share:
            other = limits[6:]
            corrected = other.copy()
            q = plan.fixed[j]
            corrected[j] += (q+sum(map(abs, coefficients(q)[1])))//2
            for row in (self.hi, self.lo):
                assert all(x+abs(row[i ^ 1]) < H for i, x in enumerate(corrected))
            high_cap = dot(corrected, self.hi)
            low_cap = dot(corrected, list(map(abs, self.lo)))+(65532 << 46)
            assert max(low_cap, high_cap+low_cap//block+1) < 1 << 63
            truncated = (high_cap >> (31+self.extra))+1
            assert truncated*nearest((1 << 48)*c, a*T) < 1 << 63
            top_error = 1+F(sum(corrected), 2*H*(1 << self.extra))+F(sum(corrected), 2*H*H)
            assert top_error/mu+F(truncated, 1 << 49)+F(9951, 10000) < 1
            other[j] = 0
            cap = dot(other, self.hi)
            self.drop = cap.bit_length()-31
            assert 0 < self.drop <= 32 and cap < H << self.drop
            step = 1 << self.drop
            scale_mu = mu*(1 << self.extra)
            weights = weights[:6]+[weights[6+j], -step/scale_mu]
            limits = limits[:6]+[limits[6+j], (cap+step-1)//step]
            # Truncating the signed window and rounding the high projection weights.
            error += (step-1)/scale_mu
            error += sum(x*abs(w+h/scale_mu)
                         for x, h, w in zip(other, self.hi, fixed, strict=True))
        self.bits = precision(weights)
        scale = 1 << self.bits
        self.words = [round(w*scale) for w in weights]
        self.limits = limits
        self.error = error+sum(n*abs(w-F(x, scale))
                               for n, w, x in zip(limits, weights, self.words, strict=True))
        self.coarse = [round(w) for w in weights]
        g = coefficients(plan.fixed[j])[2]
        margin = sum(map(abs, g))*self.error/H
        assert margin < F(1, 7)
        print("Shared, d, q, a, drop, bits, error, projected, sufficient raw",
              share, plan.d, plan.fixed[j], a, self.drop, self.bits,
              round(float(self.error), 6), round(float(margin), 7),
              round(float(rate*(1-margin)/sum(map(abs, g))), 10))

    def prefix(self, v):
        """Form the ordinary top projection except for the q column."""
        mate = self.j ^ 1
        group = [i for i in range(6) if i not in (self.j, mate)]
        shared = paired([v[i] for i in group], [self.hi[i] for i in group])
        return shared+v[mate]*self.hi[mate]

    def check_projection(self, plan, a, prefixes, beta, outputs, draws, normalized):
        c = plan.radix
        whole = nearest(a*T, c)
        fraction = nearest((a*T-whole*c)*H, c)
        reciprocal = nearest((1 << 48)*c, a*T)
        for prefix, bit, out, draw, y in zip(prefixes, beta, outputs, draws, normalized, strict=True):
            _, row, level, carry, _ = out
            top = prefix+row[self.j]*self.hi[self.j]
            assert top == paired(row, self.hi)
            bottom = paired(row, self.lo)+(draw << 46)
            z = ((top >> (31+self.extra))*reciprocal) >> 48
            assert -z-((z+bit) & 1) == level
            fixed = ((top+(bottom >> (31-self.extra))) >> self.extra)+level*fraction
            assert level*whole+(fixed >> 31) == carry
            assert ((fixed % H)-(draw << 15))/H == y

    def pack(self, values, parity):
        assert all(abs(x) <= limit and -H <= x < H
                   for x, limit in zip(values, self.limits, strict=True))
        scale = 1 << self.bits
        seed = (H*parity)*scale+scale//2
        acc = seed
        for x, w in zip(values, self.words, strict=True):
            acc = (acc+x*w) & MASK
        word = center(acc >> self.bits, R)
        assert word == center((seed+dot(values, self.words))//scale, R)
        return word

    def samples(self, y, u, v, beta, prefixes, coarse=False):
        packed = []
        for x, left, right, bit, top in zip(shift(y), u, v, beta, prefixes, strict=True):
            fixed = [right[self.j], top >> self.drop] if self.share else right
            values = [round(x*SCALE)]+left+fixed
            if coarse:
                packed.append(center(H*bit+dot(values, self.coarse), R))
            else:
                packed.append(self.pack(values, bit))
        return packed


def corrected(q, f, g, v, j, samples):
    trial = [row.copy() for row in v]
    width = len(samples)//4
    for i in range(width):
        delta = correct(q, f, g, samples[i::width])
        for row, change in zip(trial[i::width], delta, strict=True):
            row[j] += change
    return trial


def controls(codec, plan, expected, y, u, v, beta, prefixes, alternate, stats):
    j = codec.j
    q = plan.fixed[j]
    _, f, g = coefficients(q)
    rate = T/(plan.d*plan.radix)

    def passes(samples):
        trial = corrected(q, f, g, v, j, samples)
        return all((x-dot(row, plan.cofactors)) % T == 0
                   for x, row in zip(expected, trial, strict=True))

    bad = y.copy()
    bad[-1] *= -1
    assert not passes(codec.samples(bad, u, v, beta, prefixes))
    assert not passes(codec.samples(y, u, v, beta, prefixes, coarse=True))
    samples = codec.samples(y, u, v, beta, prefixes)
    samples[0] = center(samples[0]+H, R)
    assert not passes(samples)
    for factor in (0.85, 1.15):
        shifted = y.copy()
        for k, w in enumerate((g[0], -g[3], -g[2], -g[1])):
            i = k*(len(y)//4)
            sign = 1 if (w > 0) ^ (i == 0) ^ alternate else -1
            shifted[i-1] += sign*factor*rate/sum(map(abs, g))
        assert passes(codec.samples(shifted, u, v, beta, prefixes)) == (factor < 1)
    stats["directed sets"] += 1


def update(params, codecs, raw, image, y, a, alternate, draws, stats):
    plan, j, ratio = params
    c, q = plan.radix, plan.fixed[j]
    rho, f, g = coefficients(q)
    assert max(map(abs, raw)) <= GUARD*plan.s*T
    if image is not None:
        check_input(plan, j, ratio, rho, image, raw)
    bits = [x & 1 for x in raw]
    u, v, tags = inverse(plan, q, rho, raw, None, bits, alternate, stats)
    r = [dot(row, plan.parts) for row in u]
    incoming = shift([(x-z)//plan.s for x, z in zip(raw, r, strict=True)])
    expected = [plan.d*z+x for z, x in zip(r, incoming, strict=True)]
    adjusted = [bit ^ (row[j] & 1) for bit, row in zip(tags, v, strict=True)]
    beta = [(bit-sum(row)) & 1 for bit, row in zip(adjusted, v, strict=True)]
    old = predict(plan, u, v, adjusted, y)
    rows = corrected(q, f, g, v, j, old)
    prefixes = [codecs[1].prefix(row) for row in v]
    for codec in codecs:
        samples = codec.samples(y, u, v, beta, prefixes)
        for i, s in enumerate(samples):
            p = F(expected[i]-dot(v[i], plan.cofactors), T)
            dy = (F(y[i-1])-F(raw[i-1], c*c))*plan.d*c/T
            diff = H*(p-beta[i]+(dy if i else -dy))-s
            assert abs(diff-R*round(diff/R)) <= codec.error
        if image is None:
            controls(codec, plan, expected, y, u, v, beta, prefixes, alternate, stats)
        trial = corrected(q, f, g, v, j, samples)
        assert trial == rows
        stats["representatives matched"] += len(trial)
    outputs, normalized = projection(plan, j, rows, tags, draws, a)
    assert expected == [row[0] for row in outputs]
    codecs[1].check_projection(plan, a, prefixes, beta, outputs, draws, normalized)
    digits, parity, image = plan.emit(outputs, a, stats)
    assert (value(digits, c)-a*plan.d*value(raw, c)) % (c**len(raw)+1) == 0
    assert all(abs(F(x)-F(z, c)) < F(4, 10**9)
               for x, z in zip(normalized, digits, strict=True))
    stats["words"] += len(raw)
    return digits, parity, image, normalized


def run(lib):
    eligible()
    rng = Random(SEED)
    stats = Counter()
    for make_plan in first, second:
        for q, _ in TARGETS:
            params = weighted(make_plan, q)
            plan, j, _ = params
            codecs = {a: [Predictor(plan, j, a, share) for share in (False, True)] for a in (1, 3)}
            for pair in codecs.values():
                for codec in pair:
                    for sign in (-1, 1):
                        endpoints = [sign*limit for limit in codec.limits]
                        for bit in (0, 1):
                            codec.pack(endpoints, bit)
                            stats["endpoints"] += 1
            limit = int(GUARD*plan.s*T)
            for n in (8, 32, 64):
                for alternate in (False, True):
                    for a in (1, 3):
                        raw = [limit, -limit, limit-1, 1-limit, 0, 1, -1]
                        raw += [rng.randint(-limit, limit) for _ in range(n-8)]+[limit]
                        image = None
                        for factor in (a, 1, 3, 3, 1, 3, 1):
                            if image is None:
                                stats["seeds"] += 1
                                y = [x/plan.radix**2 for x in raw]
                            else:
                                stats["squares"] += 1
                                raw = square(digits)
                                assert [x & 1 for x in raw] == [
                                    0 if i & 1 else parity[i//2] ^ parity[i//2+n//2] for i in range(n)]
                                y = real_square(lib, normalized, True)
                            draws = [4, 65532]+[8*rng.randrange(8192)+4 for _ in range(n-2)]
                            state = update(params, codecs[factor], raw, image, y, factor, alternate, draws, stats)
                            digits, parity, image, normalized = state
    assert stats["seeds"] == 48 and stats["squares"] == 288 and stats["words"] == 11648
    assert stats["directed sets"] == 96
    print("Replay", dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic assertions")
    with TemporaryDirectory() as folder:
        run(native(folder))
