"""Prune one packed complex child while retaining half a modular field."""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import isqrt
from random import Random
from sys import argv
from tempfile import TemporaryDirectory

import numpy as np
from flint import arb, ctx

import gfn_discovery_lift_quarters as quarters
import gfn_discovery_lift_radix as radix
from gfn_discovery_interval_repair import roots
from gfn_discovery_lift_quarters import FIXED_ERROR, H, REFERENCE, TARGETS
from gfn_discovery_parity_check import GUARD, R, center, mont, nearest
from gfn_discovery_quarter_mask import N, first, second
from gfn_discovery_real_lift import T, real_square
from gfn_dither import dot, shift, square, value


UNIT = (19, 18, -31, -11, 0, 11, 31, -18)
RECIPROCAL = (34603, 31969, 24468, 13242, 0, -13242, -24468, -31969)
ONE = (1, 0, 0, 0, 0, 0, 0, 0)
DOT_ERROR = 1e-7


def row(poly, i):
    """Row i of multiplication by poly modulo Y^8 + 1."""
    return tuple(poly[i-j] if j <= i else -poly[i-j] for j in range(8))


def mul(poly, words):
    return tuple(dot(row(poly, i), words) for i in range(8))


@cache
def weights(q):
    for b in range(1, isqrt(q//2)+1):
        a = isqrt(q-b*b)
        if a*a+b*b == q:
            break
    assert a > b and a*a+b*b == q
    keep = tuple(r for r in roots(q) if (a+b*r*r) % q == 0)
    assert len(keep) == 2 and sum(keep) == q
    f = (a, 0, 0, 0, b, 0, 0, 0)
    g = (a, 0, 0, 0, -b, 0, 0, 0)
    k, inverse = mul(UNIT, g), mul(RECIPROCAL, f)
    assert mul(UNIT, RECIPROCAL) == ONE and mul(k, inverse) == (q, *ONE[1:])
    return keep, g, k, inverse


def bounds():
    for q, _ in TARGETS:
        keep, g, k, inverse = weights(q)
        a, b = g[0], -g[4]
        mass = sum(map(abs, k))
        assert H*mass < 1 << 63 and max(map(abs, inverse)) < H
        limit = q*(1+GUARD+Fraction(8192, 5450)+Fraction(FIXED_ERROR, H))/2
        assert limit < H
        print("q, A, B, roots, norms, signed cap", q, a, b, keep, mass,
              sum(map(abs, inverse)), int(limit))
        with ctx.workprec(160):
            theta = arb.pi()/8
            # Bound the omitted projection for an arbitrary signed input box.
            strengths = []
            for j in (1, 3, 5, 7):
                z = sum(x*(theta*j*i).cos() for i, x in enumerate(UNIT))
                strengths.append(abs(z)*arb(q).sqrt())
            support = sum(abs(sum(x*(theta*(i-j)).cos() for j, x in enumerate(k)))
                          for i in range(8))/4
            dropped = support*995/1000
            budget = 1-dropped-arb(mass)*FIXED_ERROR/H
            ceiling = 4*5450*budget/sum(strengths[1:])
            assert strengths[0] < .25 and 0 < dropped < .32 and ceiling > .0024
            print("Omitted support, retained disk ceiling",
                  dropped.str(12), ceiling.str(12))
    # Gross half-field credit, counting each wide operation as a single visit.
    credit = 4096*(641+591+1286)*32/(2*N)
    inner = .75*(16*25+52)/8
    replay = inner+(25+30)/8
    pruned = inner+(23+26)/8
    predictor = 12+7+3
    assert credit == 78.6875 and pruned == 48.5
    print("Credit, replay real, ideal real, with conversions and predictor,",
          "plus K and half L", credit, replay, pruned,
          pruned+2+predictor, pruned+2+predictor+8+4)


def project(x):
    """Independent real projector onto odd frequencies other than ±1 mod 16."""
    indices = np.arange(8)
    omit = np.cos((indices[:, None]-indices)*np.pi/8)/4
    return ((np.eye(8)-omit) @ np.asarray(x).reshape(8, -1)).ravel()


def short(lib):
    rng = Random(radix.SEED)
    words, worst = 0, 0.
    for n in (32, 128, 512, 2048):
        x = [rng.randint(-32, 32) for _ in range(n)]
        vectors = [x, [32, -32]*(n//2)]
        for slot in (0, 1, n//2-1, n//2, n-1):
            vector = [0]*n
            vector[slot] = -32
            vectors.append(vector)
        for vector in vectors:
            expected = project(shift(square(vector)))/1024
            output = radix.predict(lib, np.asarray(vector)/32, "partial")
            error = float(np.max(np.abs(output-expected)))
            assert error < .01, (n, error)
            worst = max(worst, error)
            words += n
    print("Direct projected words, worst error", words, round(worst, 10))


def changes(b, inverse, factors, q):
    """One wrapped low dot and two modular products for each output pair."""
    out = [0]*8
    for i in range(4):
        low = 0
        for w, x in zip(row(inverse, i), b, strict=True):
            low = center(low+w*x, R)
        for j, weight in zip((i, i+4), factors, strict=True):
            out[j] = mont(low*weight, q)
    return out


def correct(plan, q, packed, words, expected, stats):
    """Compare low-product recovery with exact octet arithmetic and D mod T."""
    _, g, k, inverse = weights(q)
    index = plan.fixed.index(q)
    scale = plan.cofactors[index]//(T//q)
    assert scale in (1, 3)
    partner = -g[4]*pow(g[0], -1, q) % q
    factors = [center(2*R*r*pow(scale, -1, q), q) for r in (1, partner)]
    stride = len(packed)//8
    for start in range(stride):
        lifted = mul(k, packed[start::stride])
        assert max(map(abs, lifted)) < 1 << 63
        b = tuple(nearest(x, R) for x in lifted)
        exact = mul(inverse, b)
        assert max(map(abs, exact)) < H
        # Perturb one rounded b and run the same low products before comparing.
        fault = list(b)
        fault[stats["faults"] % 8] += 1
        bad = changes(fault, inverse, factors, q)
        detected = False
        for j, change in enumerate(changes(b, inverse, factors, q)):
            assert (scale*change-2*exact[j]) % q == 0
            slot = start+j*stride
            v = words[slot]
            diff = expected[slot]-dot(v, plan.cofactors)
            if (diff-bad[j]*plan.cofactors[index]) % T:
                detected = True
            assert abs(v[index]+change) < H
            v[index] = center(v[index]+change, q)
            assert (expected[slot]-dot(v, plan.cofactors)) % T == 0
        assert detected
        stats["faults"] += 1


def connected(lib):
    rng = Random(radix.SEED+1)
    stats = Counter()
    for plan in first(), second():
        c = plan.radix
        limit = int(GUARD*plan.s*T)
        for q, _ in TARGETS:
            keep = weights(q)[0]
            for n in (32, 128):
                for alternate in (False, True):
                    for a in (1, 3):
                        raw = [limit, -limit, limit-1, 1-limit, 0, 1, -1]
                        raw += [rng.randint(-limit//8, limit//8) for _ in range(n-7)]
                        predicted = project([x/c**2 for x in raw])
                        image = None
                        for factor in (a, 1, 3, 3, 1, 3, 1):
                            if image is not None:
                                before = plan.d*value(digits, c)
                                raw = square(digits)
                                shifted = radix.predict(lib, normalized, "partial")
                                predicted = np.roll(shifted, -1)
                                predicted[-1] *= -1
                            assert max(map(abs, raw)) <= limit and max(abs(predicted)) < 8192
                            bits = [x & 1 for x in raw]
                            u, v, parity = quarters.inverse(plan, q, keep, raw, image,
                                                            bits, alternate, stats)
                            packed = quarters.predict(plan, u, v, parity, predicted)
                            r = [dot(x, plan.parts) for x in u]
                            tail = [(x-y)//plan.s for x, y in zip(raw, r, strict=True)]
                            expected = [plan.d*x+y for x, y in zip(r, shift(tail), strict=True)]
                            assert parity == [x & 1 for x in expected]
                            correct(plan, q, packed, v, expected, stats)
                            draws = [4, 65532]+[8*rng.randrange(8192)+4 for _ in range(n-2)]
                            state = quarters.emit(plan, factor, v, parity, draws, expected, stats)
                            after = plan.d*value(state[0], c)
                            assert (after-plan.d**2*factor*value(raw, c)) % (c**n+1) == 0
                            if image is not None:
                                assert (after-factor*before**2) % (c**n+1) == 0
                                stats["steps"] += 1
                            digits, _, image, normalized = state
                            stats["words"] += n
    assert stats["steps"] == 192 and stats["words"] == 17920 and stats["faults"] == 2240
    print("Connected", dict(stats))


def inspect(reference, estimate, ratio, kernel):
    """Measure distance to the rounding boundary, including fixed-point error."""
    error = (estimate-reference).reshape(8, -1)
    matrix = np.asarray([row(kernel, i) for i in range(8)], dtype=float)
    size = np.abs(matrix @ error)/ratio
    # Re-evaluate the worst row using the exact binary64 input values.
    i, j = np.unravel_index(np.argmax(size), size.shape)
    pos = int(j)
    exact = [Fraction(float(y[pos]))-Fraction(float(x[pos]))
             for x, y in zip(reference.reshape(8, -1), estimate.reshape(8, -1), strict=True)]
    peak = abs(mul(kernel, exact)[int(i)])/Fraction(ratio)
    assert abs(peak-Fraction(float(size[i, j]))) < Fraction(DOT_ERROR)
    margin = sum(map(abs, kernel))*(REFERENCE/ratio+FIXED_ERROR/H)+DOT_ERROR
    forced = size-margin > 1
    possible = size+margin >= 1
    residual = np.abs(size-2*np.rint(size*.5))
    quiet = np.all(residual+margin < .75, axis=0)
    hidden = np.count_nonzero(np.any(forced, axis=0) & quiet)
    return (round(float(peak), 7), round(float(peak)+margin, 7),
            int(forced.sum()), int(possible.sum()), int(hidden))


def panel(lib, name, x, ratio):
    reference = np.roll(real_square(lib, x), 1)
    reference[0] *= -1
    peak = float(np.max(np.abs(reference)))
    assert ratio >= 5450 and np.mean(x*x) < .259
    assert peak+REFERENCE < float(GUARD)*ratio
    projected = project(reference)
    result = []
    for arm in ("scaled", "partial"):
        estimate = radix.predict(lib, x, arm)
        assert np.max(np.abs(estimate)) < 8192
        target = projected if arm == "partial" else reference
        error = float(np.max(np.abs(estimate-target)))
        scores = []
        for q, _ in TARGETS:
            _, g, k, _ = weights(q)
            scores.append(inspect(reference, estimate, ratio, k if arm == "partial" else g))
        print(name, arm, round(peak, 5), round(float(np.max(np.abs(estimate))), 5),
              round(error, 10), *scores)
        result.append(scores)
    return result


def physical(lib):
    signs = np.frombuffer(Random(radix.SEED).randbytes(N), dtype=np.uint8)
    results = [panel(lib, "signs", (signs & 1).astype(float)-.5, 5450)]
    raw = np.frombuffer(Random(radix.SEED+1).randbytes(4*N), dtype="<u2")
    results.append(panel(lib, "triangle", (raw[:N].astype(float)-raw[N:])/65536, 5450))
    plan = second()
    angle = np.arange(N, dtype=float)*(np.pi/N)
    for frequency in (1, 3, 5, 7):
        wave = .073*np.cos(frequency*angle)
        results.append(panel(lib, f"wave-{frequency}", np.rint(wave*2**25)*2**-25,
                             T/(plan.d*plan.radix)))
    for name, plan in (("484", first()), ("538", second()), ("padded", first())):
        if name == "padded":
            exponent = int(radix.head(radix.SPAN) >> (radix.SPAN-211))
            pair = quarters.power_prefix(plan, exponent, False)
        else:
            pair = quarters.prefix(plan)
        for tag, digits in zip(("redraw", "balanced"), pair, strict=True):
            results.append(panel(lib, name+"-"+tag, digits, T/(plan.d*plan.radix)))
        del pair, digits
    for arm, label in enumerate(("scaled", "partial")):
        for field, (q, _) in enumerate(TARGETS):
            scores = [result[arm][field] for result in results]
            print("Summary", label, q, "passes, forced, possible, hidden octets",
                  sum(s[3] == 0 for s in scores), *(sum(s[i] for s in scores) for i in (2, 3, 4)))


if __name__ == "__main__":
    if not __debug__ or argv[1:] not in ([], ["--short"]):
        raise SystemExit("enable assertions and use no arguments or --short")
    bounds()
    with TemporaryDirectory() as folder:
        library = radix.native(folder)
        short(library)
        connected(library)
        if not argv[1:]:
            physical(library)
